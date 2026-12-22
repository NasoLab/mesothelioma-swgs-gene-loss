# Rights, attribution and privacy

This is a source candidate for review. No software license has been selected or granted for this package. Approval from the rights holders, copyright notices and final distribution terms remain pending. The research scope describes the evidence and intended use.

## Sources

The original pipeline credits Maxwell Douglas, Branden Lynch, Ding Ma and Sheila Nicholson. The related workflow also records Richard Corbett's contributions. Contributor credit does not establish ownership of the manuscript-specific work. [Source identities](upstream.tsv) identify the original routines and transformations. The MIT decision on an earlier relatedness release does not establish authority over these additions.

The candidate includes the prespecified study intervals and a small table of gene and coding coordinates derived from the GENCODE consortium's v49 comprehensive annotation with MANE tags. Credit GENCODE, Ensembl and the NCBI/EMBL-EBI MANE collaboration when reusing those measurements. See [GENCODE data access](https://www.gencodegenes.org/pages/data_access), [EMBL-EBI terms](https://www.ebi.ac.uk/about/terms-of-use/) and [Ensembl data policy](https://www.ensembl.org/info/about/legal/disclaimer.html). These coordinate facts have separate provenance from project software. Confirm attribution with the rights review before public posting.

The preparation script consumes locally obtained [NCBI GRCh38](../reference/README.md), [UCSC cytobands](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/) and [Boyle Lab blacklist v2](https://github.com/Boyle-Lab/Blacklist/releases/tag/v2.0). Users must comply with the terms for their sources and use. The distribution omits the original tracks, merged exclusions, PRE window table, GTF, genome, BWA indexes, adapters, containers, dependency packages and PE150 annotation. External tools and images retain their authors' terms. No commercial database or institutional service is required for the synthetic examples or the six-gene code.

Additional cancer-gene analyses used separate resources including IntOGen, the [OncoKB Cancer Gene List](https://www.oncokb.org/cancerGenes) and a COSMIC-derived field. Those resources and the extended analysis are outside this release. Check provider permissions for redistribution or commercial use, including [COSMIC licensing](https://www.sanger.ac.uk/innovation/licenses/). Historical tumour fitting requires separate annotated bins and software provenance. Exact study replay requires authorized access to the protected data, donor designations and fixed bank.

## Handling real data

This tree is history-free. It contains no study manifests, patient sequencing files, clinical crosswalks, record-level measurements or calls, manual reviews, assay results, notebooks, figures, credentials or logs. Example sequences, IDs, bank values and assay labels are artificial. Only aggregate validation findings are reported.

Run real analyses under appropriate access controls. FASTQ filenames, BAM headers, read groups, labels, QC warnings, paths, donor lists, profiles and logs can all carry sensitive information. Do not stage run directories or the underlying research repository for public distribution. Ignore patterns are a convenience. Audit each new export, including any added Git history and all generated files.
