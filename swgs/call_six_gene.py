#!/usr/bin/env python3
"""Frozen experimental policy over saved normalized evidence; no assay inputs.

This is the interpretation layer, not a BAM processor or normalization pipeline.
Unknown input columns are discarded before computation, including any labels.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

PACKAGE=Path(__file__).resolve().parent
KEY=['sample_id','gene']
INPUT_FIELDS=KEY+['cohort','PRE_exact_ratio','SW20_exact_ratio','HF_exact_ratio','raw_mean_coverage',
    'PRE_measurement_status','PRE_QC','PRE_flank','PRE_arm','flank_left_n','flank_right_n',
    'native_gene_bin_PRE_median','native_gene_bin_n','HF_measurement_status','HF_guardrail_status',
    'SW20_canonical_ratio','SW20_gene_evidence_strength','SW20_reference_status',
    'SW20_measurement_geometry_support','SW20_measurement_concordance','donor_count',
    'technical_QC_status','QC_warnings','analysis_group_id','analysis_group_type','bam_prefix_run_counts']
REFERENCE_FIELDS=KEY+['PRE_exact_ratio','HF_exact_ratio','PRE_flank','PRE_arm','native_gene_bin_PRE_median']


def parameters(path=None):
    return json.loads(Path(path or PACKAGE/'method_parameters.json').read_text())


def call(frame,normal_bank,params=None):
    """Return LOSS/NO_LOSS or NA with explicit availability; no imputed values."""
    params=params or parameters()
    missing=set(INPUT_FIELDS)-set(frame.columns)
    if missing: raise ValueError('Missing input columns: '+','.join(sorted(missing)))
    x=frame[INPUT_FIELDS].copy().reset_index(drop=True)
    bank=normal_bank[REFERENCE_FIELDS].copy()
    if x.duplicated(KEY).any() or bank.duplicated(KEY).any():raise ValueError('Duplicate specimen-gene records')
    if not x.gene.isin(params['genes']).all():raise ValueError('Unsupported gene')
    if not x.cohort.isin(['tumour','normal']).all():raise ValueError('Cohort must be tumour or normal')
    if (x.groupby('sample_id').cohort.nunique()>1).any():raise ValueError('Conflicting specimen cohort')
    if len(bank)!=276 or bank.sample_id.nunique()!=46 or set(bank.gene)!=set(params['genes']) or not bank.groupby('gene').size().eq(46).all():
        raise ValueError('The selected normal bank requires 46 specimens x six genes')
    bad_donor=x.donor_count.notna() & (~np.isfinite(x.donor_count)|x.donor_count.lt(0)|x.donor_count.mod(1).ne(0))
    if bad_donor.any():raise ValueError('Invalid donor count')
    recognized=params['paired_positive_categories']+params['primary_negative_categories']
    if (~x.SW20_gene_evidence_strength.isin(recognized+['not_assessable']) & x.SW20_gene_evidence_strength.notna()).any():
        raise ValueError('Unmapped SW20 evidence category')
    finite_depth=lambda col: np.isfinite(col)&col.ge(0)
    x['PRE_ok']=finite_depth(x.PRE_exact_ratio)&finite_depth(x.raw_mean_coverage)&x.PRE_measurement_status.eq('available')
    x['PRE_ok'] &= x.PRE_QC.map(lambda s:json.loads(s).get('measurement_valid') is not False)
    # Recovered combined-v1 primary validity, before its categorical interpretation.
    primary=x.SW20_gene_evidence_strength.isin(recognized)&finite_depth(x.SW20_exact_ratio)&finite_depth(x.SW20_canonical_ratio)
    primary &= x.SW20_reference_status.eq('valid')&x.SW20_measurement_geometry_support.isin(params['geometry_support_categories'])&x.SW20_measurement_concordance.isin(params['concordance_categories'])
    primary &= x.raw_mean_coverage.isna()|finite_depth(x.raw_mean_coverage)
    x['SW20_primary_available']=primary
    x['SW20_donor_supported_available']=primary&x.donor_count.ge(1)
    x['SW20_donor_state']=np.select([x.donor_count.isna(),x.donor_count.eq(0),x.donor_count.eq(1)],['unknown','zero_donor_fallback','one_donor'],default='multiple_donors')
    x['fallback_required']=~x.SW20_donor_supported_available
    x['HF_ok']=x.HF_measurement_status.eq('available')&np.isfinite(x.HF_exact_ratio)&x.HF_exact_ratio.gt(0)
    # Exact threshold-audit completeness definition; no gene/flank contrast gate.
    x['regional_complete']=np.isfinite(x.PRE_flank)&x.PRE_flank.gt(0)&np.isfinite(x.PRE_arm)&np.isfinite(x.native_gene_bin_PRE_median)&x.flank_left_n.gt(0)&x.flank_right_n.gt(0)
    refs=[]
    for r in x.itertuples():
        n=bank[bank.gene.eq(r.gene)]
        if r.cohort=='normal':n=n[n.sample_id.ne(r.sample_id)]
        med={c:n[c].median() for c in REFERENCE_FIELDS[2:]}
        # Required baselines cannot be synthesized when missing or invalid.
        if any(not np.isfinite(v) or v<=0 for v in med.values()):raise ValueError('Missing/invalid fixed normal baseline for '+r.gene)
        support=[1-r.PRE_flank/med['PRE_flank'],1-r.PRE_arm/med['PRE_arm']]
        if r.native_gene_bin_n>params['native_gene_bin_min_exclusive']:
            support.append(1-r.native_gene_bin_PRE_median/med['native_gene_bin_PRE_median'])
        with np.errstate(divide='ignore',invalid='ignore'):
            refs.append(dict(normal_reference_n=len(n),PRE_normal_median=med['PRE_exact_ratio'],HF_normal_median=med['HF_exact_ratio'],
                p_log2=np.log2(r.PRE_exact_ratio/med['PRE_exact_ratio']),h_log2=np.log2(r.HF_exact_ratio/med['HF_exact_ratio']),
                delta_log2=np.log2(r.SW20_exact_ratio/r.HF_exact_ratio) if r.HF_ok and r.SW20_exact_ratio>0 else np.nan,
                coherent_support=max(support) if r.regional_complete else np.nan))
    x=pd.concat([x,pd.DataFrame(refs,index=x.index)],axis=1)
    x['spatial_corroboration']=x.coherent_support.ge(params['spatial_depletion_min']).astype('boolean').where(x.regional_complete)
    paired=x.SW20_gene_evidence_strength.isin(params['paired_positive_categories'])
    x['rescue_eligible']=x.SW20_donor_supported_available&~paired
    x['rescue_inputs_available']=x.HF_ok&np.isfinite(x.delta_log2)&x.p_log2.notna()&x.h_log2.notna()&x.regional_complete
    numerical=x.delta_log2.ge(params['positive_delta_min_log2'])&x.p_log2.le(params['PRE_HF_depletion_max_relative_log2'])&x.h_log2.le(params['PRE_HF_depletion_max_relative_log2'])&(x.p_log2-x.h_log2).abs().le(params['PRE_HF_max_relative_difference_log2'])
    x['attenuation_rescue_flag']=x.rescue_eligible&x.rescue_inputs_available&numerical&x.spatial_corroboration.fillna(False)
    x['rescue_unassessed']=x.rescue_eligible&~x.rescue_inputs_available
    # Noneligible records have rescue=False, not an invented negative HF assessment.
    x['attenuation_assessed']=x.rescue_inputs_available
    prediction=pd.Series(pd.NA,index=x.index,dtype='string')
    sw=x.SW20_donor_supported_available
    prediction.loc[sw]=np.where((paired|x.attenuation_rescue_flag)[sw],'LOSS','NO_LOSS')
    depth=x.PRE_exact_ratio.le(params['PRE_fallback_ratio_max']).astype('boolean')
    fallback=(depth&x.spatial_corroboration).where(x.PRE_ok)
    prediction.loc[~sw]=fallback[~sw].map({True:'LOSS',False:'NO_LOSS'}).astype('string')
    x['prediction']=prediction
    x['decision_available']=prediction.notna()
    x['decision_missing_reason']=np.select([prediction.notna(),~x.PRE_ok,x.fallback_required&~x.regional_complete],['','invalid_or_missing_PRE','required_spatial_context_unavailable'],default='required_input_unavailable')
    x['primary_measurement_source']=np.where(sw,'SW20','PRE')
    x['fallback_status']=np.where(sw,'not_required',np.where(prediction.notna(),'PRE_fallback_used','PRE_fallback_unavailable'))
    x['route']=np.where(sw,np.where(x.attenuation_rescue_flag,'attenuation_rescue','SW20_primary'),'PRE_fallback')
    x['QC_review_flag']=x.technical_QC_status.eq('warning')
    x['QC_flags']=x.QC_warnings
    x['method_version']=params['method_version']
    return x


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--normal-bank',type=Path,required=True)
    parser.add_argument('--parameters',type=Path,default=PACKAGE/'method_parameters.json')
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    read=lambda p:pd.read_csv(p,float_precision='round_trip')
    result=call(read(args.input),read(args.normal_bank),parameters(args.parameters))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    result.to_csv(args.output,index=False,na_rep='NA',float_format='%.17g')
    print(json.dumps(dict(method_version=parameters(args.parameters)['method_version'],rows=len(result),decided=int(result.decision_available.sum()))))


if __name__=='__main__':main()
