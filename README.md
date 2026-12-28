# Gigartinales Molecular Phylogenetics

Reproducible molecular phylogenetics and evolutionary bioinformatics workflow using public COI sequences from *Mazzaella* (Rhodophyta, Gigartinales).

## Workflow

GenBank retrieval → Metadata curation → COI extraction → Multiple sequence alignment → Maximum-likelihood inference → Taxonomic assessment → Haplotype characterization → Visualization.

## Demonstration results

| Metric | Result |
|---|---:|
| Ingroup records | 624 |
| Outgroup (*Phyllophora crispa*, MN184515) | 1 |
| Initial alignment | 1,600 bp |
| Sites retained at 95% ACGT coverage | 573 |
| Final tree tips | 625 |
| Monophyletic taxonomic labels | 18 |
| Non-monophyletic labels | 6 |
| Singleton labels (not evaluable) | 3 |
| Complete ingroup sequences | 602 |
| Unique complete COI haplotypes | 111 |
| Variable sites in complete subset | 206 |

## Requirements and execution

R 4.5.1, IQ-TREE 3.1.3, and R packages `rentrez`, `ape`, `Biostrings`, and `DECIPHER`. Run from the repository root. Install any additional dependencies required by the individual modules.

```r
source('run_pipeline.R')
run_pipeline(iqtree='path/to/iqtree3')
```

The pipeline uses the archived GenBank inputs in `data/reference/`. Retrieval is available separately through module 01; a new query may return different records. Running the pipeline regenerates outputs and reruns IQ-TREE, overwriting existing results.

Maximum-likelihood inference uses ModelFinder, 1,000 ultrafast bootstrap replicates, 1,000 SH-aLRT replicates, and seed 20261227.

## Results and visualizations

![COI phylogeny](outputs/08_figures/01_coi_phylogeny.png)

![Alignment coverage](outputs/08_figures/02_alignment_coverage.png)

![Taxonomic monophyly](outputs/08_figures/03_taxonomic_monophyly.png)

![Haplotype frequencies](outputs/08_figures/04_haplotype_frequencies.png)

## Scope and limitations

This portfolio demonstration uses public database records, not unpublished research data. Taxonomic labels follow GenBank annotations. Monophyly is a topological assessment of a single-marker tree, not a formal species-delimitation test. Haplotype counts exclude incomplete sequences and are pooled across taxonomic labels; they are not population-level diversity estimates. Coverage filtering is not a substitute for comprehensive coding-sequence quality assessment.

## Technical competencies

NCBI data mining, biological metadata processing, R programming, sequence manipulation, multiple sequence alignment, external command-line tool integration, maximum-likelihood phylogenetics, reproducible workflows and scientific visualization.

## Author

Alejandro Montecinos, PhD
