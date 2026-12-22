# Rights, attribution and privacy

## Software license

The project software is distributed under the [GNU General Public License, version 3 only](../LICENSE) (SPDX `GPL-3.0-only`). Copyright in the original software and subsequent contributions remains with the respective rights holders. There is no warranty, including for merchantability or fitness for a particular purpose. The discussion of research use describes the validation scope and adds no restriction to the GPL.

## Attribution and upstream terms

The original pipeline credits Maxwell Douglas, Branden Lynch, Ding Ma and Sheila Nicholson. Richard Corbett contributed the gene-loss analysis and workflow adaptations. Branden Lynch contributed earlier trimming, alignment and duplicate-marking work in the Huntsman workflow. These are contributor credits. They do not assign ownership to any author, hosting organization or institution.

The [source ledger](upstream.tsv) identifies code and coordinate sources by digest. The FASTQ adapter implements commands from the shared processing workflow. The predecessor [sWGS relatedness release](https://github.com/NasoLab/swgs-relatedness/tree/c88db1bd303ab6ff0af09bf71f371d8d3307c5d0) carries an [MIT license](https://github.com/NasoLab/swgs-relatedness/blob/c88db1bd303ab6ff0af09bf71f371d8d3307c5d0/LICENSE). The MIT terms continue to apply to inherited MIT material. The complete notice is preserved below. No relatedness matcher, clonality helper or purity-estimation source is included.

The Python packages are installed separately. Their declared project licenses include BSD terms for NumPy and pandas, MIT terms for pysam, pytz and six, dual BSD or Apache terms for python-dateutil and Apache-2.0 for tzdata. See the individual distributions for their bundled components. FASTQ tools run as separate programs. No executable, wheel, library source or image is redistributed here. Check the terms of each component before distributing a combined environment.

## Reference data and external resources

The candidate includes the prespecified study intervals and a small table of gene and coding coordinates derived from the GENCODE consortium's v49 comprehensive annotation with MANE tags. Credit GENCODE, Ensembl and the NCBI/EMBL-EBI MANE collaboration when reusing those measurements. See [GENCODE data access](https://www.gencodegenes.org/pages/data_access), [EMBL-EBI terms](https://www.ebi.ac.uk/about/terms-of-use/) and [Ensembl data policy](https://www.ensembl.org/info/about/legal/disclaimer.html). These coordinate facts have separate provenance from project software.

The preparation script consumes locally obtained [NCBI GRCh38](../reference/README.md), [UCSC cytobands](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/) and [Boyle Lab blacklist v2](https://github.com/Boyle-Lab/Blacklist/releases/tag/v2.0). Users must comply with the terms for their sources and use. The distribution omits the original tracks, merged exclusions, PRE window table, GTF, genome, BWA indexes, adapters, containers, dependency packages and PE150 annotation. External tools and images retain their authors' terms. No commercial database or institutional service is required for the synthetic examples or the six-gene code.

Additional cancer-gene analyses used separate resources including IntOGen, the [OncoKB Cancer Gene List](https://www.oncokb.org/cancerGenes) and a COSMIC-derived field. Those resources and the extended analysis are outside this release. Check provider permissions for redistribution or commercial use, including [COSMIC licensing](https://www.sanger.ac.uk/innovation/licenses/). Historical tumour fitting requires separate annotated bins and software provenance. Exact study replay requires authorized access to the protected data, donor designations and fixed bank.

## Handling real data

The repository starts from a reviewed source export and contains no history from the research checkout. It contains no study manifests, patient sequencing files, clinical crosswalks, record-level measurements or calls, manual reviews, assay results, notebooks, figures, credentials or logs. Example sequences, IDs, bank values and assay labels are artificial. Only aggregate validation findings are reported.

Run real analyses under appropriate access controls. FASTQ filenames, BAM headers, read groups, labels, QC warnings, paths, donor lists, profiles and logs can all carry sensitive information. Do not stage run directories or the underlying research repository for public distribution. Ignore patterns are a convenience. Audit each new export, including any added Git history and all generated files.

## Preserved upstream permission notice

MIT License

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
