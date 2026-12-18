---
layout: page
title: A reproducible workflow for Henoch et al, 2026
modified: 2026-12-18
excerpt: "A bioinformatics workflow for our study on the *Undatipelagibacter* pangenome graph"
comments: true
authors: [alex, meren]
---

<div class="extra-info" markdown="1">

<span class="extra-info-header">Summary</span>

The purpose of this reproducible bioinformatics workflow is to give access to ad-hoc analyses and Python code that underpin our findings in the study, "**Synteny-aware microbial pangenomes reveal blueprints of genomic variation**" by Henoch et al:

<div class="pub_float">
<div class="altmetric-embed" data-badge-type="donut" data-doi="10.64898/2026.07.03.736256"></div>
<div class="__dimensions_badge_embed__" data-doi="10.64898/2026.07.03.736256" data-hide-zero-citations="true" data-legend="hover-bottom" data-style="small_circle"></div>
    <span class="pub-title"><a href="https://doi.org/10.64898/2026.07.03.736256" target="_new">Synteny-aware microbial pangenome graphs reveal blueprints of genomic variation</a></span>
    <span class="pub-authors"><span class="pub-member-author" title="An official member of the lab at the time of publication">Henoch A</span>, <span class="pub-member-author" title="An official member of the lab at the time of publication">Sever M</span>, <span class="pub-member-author" title="An official member of the lab at the time of publication">Tucker SJ</span>, <span class="pub-member-author" title="An official member of the lab at the time of publication">Trigodet F</span>, <span class="pub-member-author" title="An official member of the lab at the time of publication">Veseli I</span>, Chang T, McInerney JO, Söylev A, Freel KC, Rappé MS, <span class="pub-member-author" title="An official member of the lab at the time of publication">Eren AM</span></span>
    <div class="pub-info">
    <div class="pub-featured-image">
    <a href="/images/pubs/henoch_et_al_pangenome_graphs.png"><img src="/images/pubs/henoch_et_al_pangenome_graphs.png" style="max-width: 100px; max-height: 80px; width: auto; border: none; height: auto; margin: 0 auto; display: block; transform: translateY(15%);" /></a>
    </div>
    <div class="pub-highlights">
    <span style="display: inline-block; padding-bottom: 5px;">- Brings gene synteny into pangenomics through a novel network-pruning and graph-layout algorithm implemented in the new anvi'o programs <a href="https://anvio.org/help/main/programs/anvi-pan-genome-graph/" target="_blank">anvi-pan-genome-graph</a> and <a href="https://anvio.org/help/main/programs/anvi-display-pan-graph/" target="_blank">anvi-display-pan-graph</a>, enabling interactive, synteny-aware visualization and quantification of backgone and variable regions in a pangenome.</span><br /><span style="display: inline-block; padding-bottom: 5px;">- Analyzes 29 <i>Undatipelagibacter</i> (formerly SAR11 subclade Ia.3.VI) genomes, and reveals that genomic variability forms not a few hypervariable islands against a static backbone but a structured continuum, whose variable regions differ in scale, topology, function, and evolutionary character.</span><br /><span style="display: inline-block; padding-bottom: 5px;">- Displays epistatic co-selection in all its glory, revaling that some evolutionary processes act on entire functional subsystems, which is a notion that have significant implications on theoretical models on genome evolution.</span><br /><span style="display: inline-block; padding-bottom: 5px;">- A step-by-step user <a href="https://merenlab.org/pangraph-tutorial/" target="_blank">tutorial</a> demonstrates how to build and explore synteny-aware pangenome graphs, and a reproducible bioinformatics workflow for our study, along with raw and intermediate data products, is available <a href="https://merenlab.org/data/undatipelagibacter-pangenome-graph" target="_blank">here</a>.</span>
    </div>
    </div>
    <span class="pub-journal"> 📚 <b>bioRxiv</b> | 🔍 <a href="http://scholar.google.com/scholar?hl=en&amp;q=Synteny-aware+microbial+pangenome+graphs+reveal+blueprints+of+genomic+variation" target="_blank">Google Scholar</a> | 🔗 <a href="https://doi.org/10.64898/2026.07.03.736256" target="_blank">doi:10.64898/2026.07.03.736256</a></span>
</div>

Here is a list of links for quick access to the raw and intermediate data used in our manuscript:

* [FASTA files](https://cloud.uol.de/public.php/dav/files/pGaeW5qdPPBry3x) of the genomes of six *Pelagibacterales* genera, among them the 29 *Undatipelagibacter* genomes.
* [Anvi'o databases](https://cloud.uol.de/public.php/dav/files/xMNEMjQ5AHJS5yj) of all six genera: the contigs databases as annotated [digital microbe](https://www.nature.com/articles/s41597-024-03778-z) files, the genomes storage and pan-db of each pangenome, and the pan-graph-db and summary tables of each pangenome graph. You can visualize the *Undatipelagibacter* pangenome graph interactively at [https://merenlab.org/upg-interactive/](/upg-interactive/).
</div>

{:.notice}
If you have any questions, notice an issue, and/or are unable to find an important piece of information here, please feel free to leave a comment down below, send an e-mail to [us](/people/), or get in touch with us through Discord:

{% include _join-anvio-discord.html %}

## Study description and Introduction

Our study implements a computational workflow to study gene-centric pangenome graphs interactively and applies it to 29 circular isolates from _Undatipelagibacter_ to demonstrate that,

* Synteny-aware pangenome graphs **preserve chromosomal context that conventional pangenomes discard**, revealing an **intricate landscape of variable regions** alternating with backbone stretches across genomes,
* Variable regions are **functionally specialized and coherent units** that are distinct from the genomic backbone, rather than random assortments of genes,
* Genomic variability is distributed as a **structured continuum** rather than a binary partition of hypervariable islands and a static backbone, as evidenced by graph-derived metrics such as the "Composite Variability Score" we have implemented,
* Variable regions differ from one another in **scale, structural topology, functional identity, and evolutionary character**, clustering into distinguishable organizational patterns that likely reflect distinct evolutionary mechanisms,
* Fine-grained, **position-specific sequence divergence gradients** can be detected within otherwise conserved operons (exemplified by a volcano-shaped amino acid identity pattern centered on the Skp), and
* **Deeply conserved variable regions** with consistent functional signatures and genomic contexts are shared across genera within the _Pelagibacterales_, pointing to ancestral hotspots of variation maintained over deep evolutionary timescales.

Our reproducible bioinformatics workflow starts from the FASTA files of the genomes, and builds the pangenomes and pangenome graphs of *Undatipelagibacter* and five other *Pelagibacterales* genera itself, with the same anvi'o programs that another document related to this study [explains step by step](https://merenlab.org/tutorials/undatipelagibacter-pangenome-graph/).

The sections below produce the analyses behind,

* The top panel of __Figure 1__, which visualizes the pangenome graph, is produced in the section [visualizing the Undatipelagibacter pangenome graph](#visualizing-the-undatipelagibacter-pangenome-graph) section,
* The Sankey diagram at the bottom of __Figure 1__ is produced across the [combining the pangenome graph tables](#combining-the-pangenome-graph-tables-into-one) and [summary statistics](#calculating-summary-statistics-on-the-combined-table) sections,
* __Figure 2__, which visualizes the functional distributions of variable regions, and its associated supplementary panel are produced in the [functional distributions plots and VR/BR comparisons](#functional-distributions-plots-and-vrbr-comparisons) section,
* __Figure 3__, which connects a variable region shared by six *Pelagibacterales* genera, is based on the pangenome graphs of all six genera and the [variable regions shared across genera](#variable-regions-shared-across-genera) section,
* __Figure 4__, which visualizes the graph-derived metrics and Composite Variability Score, is produced in the [metrics](#metrics-of-the-pangenome-graph) section, and
* __Figure 5__, which visualizes position-wise sequence similarity patterns, is produced in the [position-wise comparisons](#position-wise-sequence-comparisons-around-the-highly-divergent-skp-gene) section.
* __Figure 6__, which visualizes Skp vs SurA co-evolution along with position-wise sequence similarity patterns, is reproduced in the section called [Connecting two divergence valleys: do Skp and SurA co-evolve beyond the genome?](#connecting-two-divergence-valleys-do-skp-and-sura-co-evolve-beyond-the-genome).
* This document also includes scripts and commands that will reproduce __Supplementary Figures 2, 3, 6, 7, 8, 9, 10, and 11__.


## Setting up the stage

Reproduce our study requires a few simple steps to set things up, which will not take more than a few minutes.

This reproducible workflow assumes that you have access to a conda enviornment for the development version of anvi'o (`anvio-dev`), which you can install via [https://anvio.org/install/](https://anvio.org/install/#development-version).

In addition to `anvio-dev`, the reproducible workflow requires a *second conda environment*, since some of the tools used below (such as `holoviews`) are not native to the anvio environment. To keep the two environments separate (so that the anvi'o stack stays intact and isolated from the analysis stack that is only used for downstream plotting and statistics), please run the following commands to generate a second conda enviornment:

```bash
# make sure you are not in the anvi'o environment:
conda deactivate

# create a new environment for the reproducible workflow
conda create -y -n henoch_et_al_2026 -c conda-forge -c bioconda \
        python=3.10 \
        holoviews matplotlib seaborn pandas numpy scipy biopython scikit-learn tqdm ruptures diptest dendropy famsa clonalframeml
```

The [comparison with PPanGGOLiN](#comparing-variable-regions-with-ppanggolin) at the end of the workflow needs a *third conda environment*. We keep PPanGGOLiN separate as well, since installing it into `henoch_et_al_2026` would downgrade `numpy` and `pandas`, which all other analyses use:

```bash
# create a third environment for PPanGGOLiN
conda create -y -n ppanggolin -c conda-forge -c bioconda \
        ppanggolin=2.3.3
```

You need all three environments, whether you follow the guide one step at a time or run the complete workflow in a single command with `run.sh`. At this stage, when you run `conda env list` on your terminal, you should see an output that includes at least the following three items:

```bash
anvio-dev                /[some path to]/miniconda3/envs/anvio-dev
henoch_et_al_2026        /[some path to]/miniconda3/envs/henoch_et_al_2026
ppanggolin               /[some path to]/miniconda3/envs/ppanggolin
```

If that is the case, you are ready to clone the repository of our ad-hoc scripts. For this, you can simply run the following command, which will generate a new directory in your home folder:

```
# go to your prefered directory:
cd /[some path to]

# clone the repostiory:
git clone https://github.com/merenlab/Henoch_et_al_2026_pangenome_graphs.git

# change your work directory to the scripts directory:
cd Henoch_et_al_2026_pangenome_graphs
```

At this stage, your working directory structure should look like this:

```
.
├── 00_SCRIPTS
│   ├── PGG_ANI_FILTER.py
│   ├── PGG_COMBINE.sh
│   ├── PGG_DATA_DOWNLOAD.py
│   ├── PGG_DEDUPLICATE.py
│   ├── PGG_SPECIES_RUN.sh
│   ├── PGG_WORKFLOW_MASTER.sh
│   ├── cvs_continuity_analysis.py
│   ├── export_skp_gene_aa_seqs.py
│   ├── export_sura_gene_aa_seqs.py
│   ├── functional_distribution_clustering.py
│   ├── functional_distribution_statistics.md
│   ├── metrics_clustering.py
│   ├── pgg_figures.py
│   ├── pgg_tables.py
│   ├── ppanggolin_comparison.py
│   ├── ppanggolin_export_inputs.py
│   ├── pvr_finder.py
│   ├── similarity_per_position.py
│   ├── skp_environmental_survey.py
│   ├── skp_genome_phylogenetic_congruence.py
│   ├── skp_operon_coimport_control.py
│   ├── skp_operon_coselection.py
│   ├── skp_operon_export_locus_map.py
│   ├── skp_operon_recombination.py
│   ├── skp_operon_recombination_breakpoints.py
│   ├── skp_sura_genome_tree_congruence.py
│   └── summary_statistics.py
├── 02_RESULTS
│   └── Undatipelagibacter
│       ├── SKP-PHYLOGENETICS
│       │   └── UNDATIPELAGIBACTER_SKP_GENES_AA.newick
│       ├── SURA-PHYLOGENETICS
│       │   └── UNDATIPELAGIBACTER_SURA_GENES_AA.newick
│       └── UNDATIPELAGIBACTER-PHYLOGENOMICS
│           └── UNDATIPELAGIBACTER-ALPHASCGs.newick
├── README.md
└── run.sh
```

If that is the case, we are good. The three trees in `02_RESULTS` are the phylogenetic trees that gave us the outputs on this page (more on them at the IQ-TREE steps below).

Since `run.sh` and the scripts in `00_SCRIPTS` call other scripts directly (for instance, `PGG_WORKFLOW_MASTER.sh` runs `PGG_SPECIES_RUN.sh` for every genus), all of them need to be executable. Depending on how the files reached your computer (e.g., as a ZIP archive, or through a file system that does not keep file permissions), this permission may be missing, so please set it once:

```bash
chmod +x run.sh 00_SCRIPTS/*.py 00_SCRIPTS/*.sh
```

The genomes and the databases are too large for the repository, so they come as two separate downloads. Please download only one of them:

* **the genomes**, if you want to build the pangenome graphs yourself (this takes a few hours), as described in [downloading the genomes](#downloading-the-genomes) and [building the pangenome graphs](#building-the-pangenome-graphs), or
* **our databases**, if you would rather start from the pangenome graphs we used in our study, as described in the [quick start](#quick-start-download-our-databases).

Both archives unpack into a new folder `01_DATA` in your work directory.

### Downloading the genomes

The genomes of the six *Pelagibacterales* genera, among them the 29 *Undatipelagibacter* genomes our study focuses on, are in this archive:

```bash
curl -L https://cloud.uol.de/public.php/dav/files/pGaeW5qdPPBry3x \
     -o PGG-GENOMES.tar.gz
tar -xzf PGG-GENOMES.tar.gz && rm PGG-GENOMES.tar.gz
```

This gives you one folder per genus, with its genomes in `fna`:

```
01_DATA
├── Atlantikopelagibacter
│   └── fna                 (3 genomes)
├── Coralipelagibacter
│   └── fna                 (4 genomes)
├── Fontibacterium
│   └── fna                 (6 genomes)
├── Pelagibacter
│   └── fna                 (11 genomes)
├── Undatipelagibacter
│   └── fna                 (29 genomes)
│       ├── HIMB122.fa
│       ├── (...)
│       └── HIMB1770.fa
└── Xanthinipelagibacter
    └── fna                 (3 genomes)
```

The section [building the pangenome graphs](#building-the-pangenome-graphs) below turns them into pangenome graphs.

### Quick start: download our databases

If you would rather start from the databases we used in our study, download them instead of the genomes. For each of the six genera, the archive holds the folders `02_CONTIGS`, `03_PAN`, `06_PANGRAPH` and `07_SUMMARY`:

```bash
# download and unpack the databases
curl -L https://cloud.uol.de/public.php/dav/files/xMNEMjQ5AHJS5yj \
     -o PGG-DATABASES.tar.gz
tar -xzf PGG-DATABASES.tar.gz && rm PGG-DATABASES.tar.gz

conda activate anvio-dev

# migrate all databases in case anvi'o had any database updates in between
anvi-migrate 01_DATA/*/02_CONTIGS/*.db \
             01_DATA/*/03_PAN/*.db \
             01_DATA/*/06_PANGRAPH/*.db \
             --migrate-quickly

# re-create the external genomes files, so that they point to the
# contigs databases in your work directory
for genus in 01_DATA/*/
do
    anvi-script-gen-genomes-file --input-dir "${genus}02_CONTIGS" \
                                 -o "${genus}external-genomes.txt"
done
```

If you run `run.sh` afterwards, it does not build the pangenome graphs again, since `PGG_WORKFLOW_MASTER.sh` only builds the genera with genomes in `fna`. So if you use the quick start, do not download the genomes as well.

### Running the entire workflow in one go

The file `run.sh` contains all commands on this page in the order we ran them, except for the setup steps above: it needs all three conda environments, `anvio-dev`, `henoch_et_al_2026` and `ppanggolin`, and does not create them. So once the three environments exist and the genomes or our databases are in `01_DATA`, you can also run the entire workflow in one go instead of following the sections below step by step (starting from the genomes, this will take a while, since it annotates 56 genomes and builds six pangenome graphs; either way, it also downloads two long-read co-assemblies of about 2 GB each). Please note that `run.sh` runs every step, so it generates every file of the workflow anew and overwrites the ones you already have, including the phylogenetic trees that come with the repository. The only exception are the pangenome graphs you downloaded in the quick start, which it does not build again:

```bash
bash run.sh 2>&1 | tee run.log
```

## Building the pangenome graphs

If you downloaded our databases in the [quick start](#quick-start-download-our-databases), your pangenome graphs are already in place, and you can continue with [visualizing the pangenome graph](#visualizing-the-undatipelagibacter-pangenome-graph).

Otherwise, the script `PGG_WORKFLOW_MASTER.sh` turns every genus folder of the genomes you downloaded into a pangenome graph by running `PGG_SPECIES_RUN.sh` on it, which goes through the following stages:

* **ani**: drops genomes that are identical to another genome (`PGG_DEDUPLICATE.py`) and computes the average nucleotide identity between all others ({% include PROGRAM name="anvi-compute-genome-similarity" %} with fastANI). We skip the ANI filter (`--skip ani-filter`), so every genome goes into the pangenome graph,
* **reorient**: makes every genome start with its own DnaA gene ({% include PROGRAM name="anvi-reorient-genomes" %}),
* **contigs**: generates a {% include ARTIFACT name="contigs-db" %} for every genome and annotates it with HMMs (including tRNAs), COGs, Pfams and KOfams ({% include PROGRAM name="anvi-gen-contigs-database" %}, {% include PROGRAM name="anvi-run-hmms" %}, {% include PROGRAM name="anvi-run-ncbi-cogs" %}, {% include PROGRAM name="anvi-run-pfams" %}, {% include PROGRAM name="anvi-run-kegg-kofams" %}),
* **pan**: generates the {% include ARTIFACT name="genomes-storage-db" %} and the {% include ARTIFACT name="pan-db" %} ({% include PROGRAM name="anvi-gen-genomes-storage" %}, {% include PROGRAM name="anvi-pan-genome" %}),
* **graph**: generates the {% include ARTIFACT name="pan-graph-db" %} ({% include PROGRAM name="anvi-pan-genome-graph" %}), and
* **summary**: writes the summary tables of the pangenome graph ({% include PROGRAM name="anvi-summarize" %}).

The annotation steps need the anvi'o databases for COGs, Pfams and KEGG, which you can set up once with {% include PROGRAM name="anvi-setup-ncbi-cogs" %}, {% include PROGRAM name="anvi-setup-pfams" %} and {% include PROGRAM name="anvi-setup-kegg-data" %}. Since the genomes are already in `01_DATA`, we also skip the download step of the script (`--skip download`), and run the genera one after another with 10 threads each:

```bash
conda activate anvio-dev

bash 00_SCRIPTS/PGG_WORKFLOW_MASTER.sh 01_DATA \
     --skip download \
     --skip ani-filter \
     --num_cores 10 \
     --execution sequential
```

Once it is done, every genus folder looks like this one (the logs of every step are in `00_LOGS`):

```
01_DATA/Undatipelagibacter
├── 00_LOGS
├── 01_FASTA                    (the reoriented genomes)
├── 02_CONTIGS
│   ├── HIMB122_contigs.db
│   ├── (...)
│   └── HIMB1770_contigs.db
├── 03_PAN
│   ├── Undatipelagibacter-GENOMES.db
│   └── Undatipelagibacter-PAN.db
├── 04_DIAMOND
├── 05_ANI
├── 06_PANGRAPH
│   └── Undatipelagibacter-PAN-GRAPH.db
├── 07_SUMMARY
│   ├── GENESxSYNGCs.txt
│   ├── GENOMES_DIST.newick
│   ├── GENOMES_DIST_MAT.txt
│   ├── REGIONS.txt
│   ├── SYNGCs.txt
│   └── misc_data_items
├── external-genomes.txt
├── fasta-all.txt
├── fasta-selected.txt
├── fasta.txt
├── fna
├── identical-genomes.txt
└── selected-genomes.txt
```

If that is the case, you are ready.

## Visualizing the _Undatipelagibacter_ pangenome graph

The previous step generated (or downloaded) `Undatipelagibacter-PAN.db` (an anvi'o {% include ARTIFACT name='pan-db' %} artifact) and `Undatipelagibacter-PAN-GRAPH.db` (an anvi'o {% include ARTIFACT name='pan-graph-db' %} artifact) from the FASTA files (our reproducible tutorial [here](https://merenlab.org/tutorials/undatipelagibacter-pangenome-graph/) explains these steps in detail). What constitutes the left-upper and right-upper figures of the paper's __Figure 1__ are also the recommended starting point for exploring the data:



You can also visualize the pangenome and pangenome graph by activating `anvio-dev`:

```
conda activate anvio-dev
```

And running the folowing command to visalize the {% include ARTIFACT name='pan-db' %} in your `01_DATA/Undatipelagibacter` directory,

```
anvi-display-pan -g 01_DATA/Undatipelagibacter/03_PAN/Undatipelagibacter-GENOMES.db \
                 -p 01_DATA/Undatipelagibacter/03_PAN/Undatipelagibacter-PAN.db
```

which will give you an interactive display for that shows you the 'pangenome' part of the Figure 1,

{% include IMAGE path="images/undatipelagibacter_pangenome.png" width="70" caption="The Undatipelagibacter pangenome" %}

And you can run the following command to visalize the {% include ARTIFACT name='pan-graph-db' %} in your `01_DATA/Undatipelagibacter` directory,

```
anvi-display-pan-graph -g 01_DATA/Undatipelagibacter/03_PAN/Undatipelagibacter-GENOMES.db \
                       -p 01_DATA/Undatipelagibacter/06_PANGRAPH/Undatipelagibacter-PAN-GRAPH.db
```

which will give you an interactive display for that shows you the 'pangenome graph' part of the Figure 1,

{% include IMAGE path="images/undatipelagibacter_pangenome_graph.png" width="70" caption="The Undatipelagibacter pangenome graph" %}

Using the interactive display you can zoom into any variable region, and inspect individual SynGCs together with their functional annotations, and the genomes that contribute to them.

Backbone SynGCs are colored in blue and variable regions in yellow by default, while the different SynGC types (core, duplication, rearrangement, accessory, singleton, and tRNA/rRNA) carry their own node colors that you can change through the interface. All regions are labeled and enable you to jump directly to specific variable regions of interest (e.g. VR #32, #92, #186, or #136, the four highest-CVS regions in the paper), and if you downloaded our pangenome graph in the [quick start](#quick-start-download-our-databases), its state "Paper" reproduces the exact view used in the figures (a pangenome graph you built yourself does not have this state, so its view will not be exactly the same). From any node, you can pull up the underlying genes, their amino acid sequences, and the functional annotations across all contributing genomes, which is how we drilled into individual VRs throughout the paper.

The same commands visualize the pangenome graphs of the other five _Pelagibacterales_ genera in `01_DATA`, which build __Figure 3__.

## Combining the pangenome graph tables into one

The summary stage of the workflow wrote three tables for each genus into its `07_SUMMARY` folder: `GENESxSYNGCs.txt` includes information at the gene level, `SYNGCs.txt` at the synteny gene cluster level, and `REGIONS.txt` at the region level. For easier downstream analysis we first combine the tables of all six genera into one table each, with an extra `species` column that tells which genus a row comes from. While still in `anvio-dev`, the following command generates `GENESxSYNGCs_combined.txt`, `SYNGCs_combined.txt` and `REGIONS_combined.txt` in `02_RESULTS`:

```bash
bash 00_SCRIPTS/PGG_COMBINE.sh 01_DATA 02_RESULTS
```

```no-copy
6 of 6 species have a summary.
/[some path to]/02_RESULTS/GENESxSYNGCs_combined.txt: 6 species
/[some path to]/02_RESULTS/SYNGCs_combined.txt: 6 species
/[some path to]/02_RESULTS/REGIONS_combined.txt: 6 species
```

The scripts below read these tables directly. A script that needs the gene level and the synteny gene cluster level together joins `GENESxSYNGCs` and `SYNGCs` itself, which gives it all the synteny gene cluster information per gene, and `--species` picks the genus to analyze.

For most of the commands below, we will stay in the conda environment `henoch_et_al_2026`. Let's switch to it now:

```bash
conda deactivate
conda activate henoch_et_al_2026
```

### Calculating summary statistics on the combined table

With the combined tables in place we can now generate the summary statistics for the pangenome graph. A dedicated script handles this, and you can run it with the following command once the files are in the right places (`--remove_rna` leaves out the tRNA and rRNA genes, which are 886 gene calls in 42 SynGCs; `--font` sets the font of the figures, and the scripts keep their default font if it is not installed on your system).

```bash
python3 00_SCRIPTS/summary_statistics.py \
        -g 02_RESULTS/GENESxSYNGCs_combined.txt \
        -s 02_RESULTS/SYNGCs_combined.txt \
        --species Undatipelagibacter \
        -d 02_RESULTS/Undatipelagibacter \
        -pw 6.27 \
        -ph 3.80 \
        --remove_rna \
        --font "Helvetica Neue"
```

This will generate four summary tables for you. First the `synteny_gene_clusters_summary.txt` file includes information about the different synteny gene cluster types (`node_type`). We want to make sure to see a nice 100% in the last two columns to make sure that no gene call was left out.

| |**node_type**|**num_syn_cluster**|**num_gene_calls**|**percent_syn_cluster**|**percent_gene_calls**|
|:--|:--|--:|--:|--:|--:|
|0|accessory|856|6333|22.0846|14.3965|
|1|core|1186|34394|30.5986|78.186|
|2|duplication|109|1094|2.81218|2.48693|
|3|rearrangement|351|795|9.05573|1.80723|
|4|singleton|1374|1374|35.4489|3.12344|
|Total||3876|43990|100|100|

Similar to the `synteny_gene_clusters_summary.txt` file we have the second summary table the `gene_clusters_summary.txt` that includes information about the different gene cluster types (`gene_cluster_type`) that created the synteny gene clusters. And again we check for 100% in the last two columns to make sure everything is in place.

| |**gene_cluster_type**|**num_gene_cluster**|**num_gene_calls**|**percent_gene_cluster**|**percent_gene_calls**|
|:--|:--|--:|--:|--:|--:|
|0|accessory|1016|7182|28.1831|16.3264|
|1|core|1213|35430|33.6477|80.541|
|2|singleton|1376|1378|38.1692|3.13253|
|Total||3605|43990|100|100|

And you probably guessed it, we have a third similar table `regions_summary.txt` that includes the same information but based on the pangenome graphs regions.

| |**region_type**|**num_gene_calls**|**num_regions**|**num_syn_cluster**|**percent_syn_cluster**|**percent_gene_calls**|**percent_regions**|
|:--|:--|--:|--:|--:|--:|--:|--:|
|0|backbone|35235|164|1215|31.3467|80.0977|48.8095|
|1|variable|8755|172|2661|68.6533|19.9023|51.1905|
|Total||43990|336|3876|100|100|100|

The final summary table `conversion_summary` combines the information of all three other files and shows the conversion from gene cluster to synteny gene cluster to region and the number of gene calls per these conversion.

| |**gene_cluster_type**|**node_type**|**region_type**|**num_syn_cluster**|**num_gene_cluster**|**num_gene_calls**|**percent_gene_cluster**|**percent_syn_cluster**|**percent_gene_calls**|**conversion_factor**|
|:--|:--|:--|:--|--:|--:|--:|--:|--:|--:|--:|
|0|accessory|accessory|variable|856|856|6333|23.7448|22.0846|14.3965|1|
|1|accessory|duplication|variable|53|18|170|0.499307|1.36739|0.386451|2.94444|
|2|accessory|rearrangement|variable|343|142|679|3.93897|8.84933|1.54353|2.41549|
|3|core|core|backbone|1186|1186|34394|32.8988|30.5986|78.186|1|
|4|core|duplication|Both|39|16|543|0.443828|1.00619|1.23437|2.4375|
|5|core|duplication|backbone|13|7|377|0.194175|0.335397|0.857013|1.85714|
|6|core|rearrangement|variable|8|4|116|0.110957|0.206398|0.263696|2|
|7|singleton|duplication|variable|4|2|4|0.0554785|0.103199|0.00909298|2|
|8|singleton|singleton|variable|1374|1374|1374|38.1137|35.4489|3.12344|1|
|Total||||3876|3605|43990|100|100|100|1.07517|

The script also generated a figure `conversion_summary_sankey.png` to visualize this exact information as a nice sankey diagram. This figure is the second part of the paper's __Figure 1__.

{% include IMAGE path="images/conversion_summary_sankey.png" width="70" caption="Unedited sankey plot output" %}

## Functional distributions plots and VR/BR comparisons

The __Figure 2__ of the paper shows the functional distributions patterns of the pangenome graph's variable regions. The following script generates these patterns, creates a dendrogram based on the patterns and calculates the Hellinger distance violin plots based on 10,000 null rounds of consecutive backbone genes.

Under the hood, the script does three things in sequence. (1) for every variable region it counts the genes that fall into each COG24 category and normalizes them into a proportion vector, which is what you see as the stacked bar plot in the middle column of __Figure 2__ (the bars show the 11 most frequent categories, and all others as 'Others'). (2) it clusters these per-region proportion vectors with Ward linkage on Euclidean distances and draws the dendrogram on the left; cutting that dendrogram at the height shown in the figure creates the six functional clusters that we discussed in the paper. (3) it tests whether the genes of a VR differ in function from the backbone of their own genome. For each genome, the script computes the Hellinger distance between the COG24 categories of its genes in the VR and those of its backbone genes, and compares it with 10,000 windows of the same number of consecutive backbone genes of that genome, which turns the distance into a z-score. For every VR, the script tests the genome with the most genes in the region (`--statistic max_expansion`), and corrects the p-values of all VRs for multiple testing (Benjamini–Hochberg). The null distribution of this z-score is plotted as the gray violin, the observed z-score as the black dot on the right-hand side of the figure, and the q-value (with the number of genes of the tested genome) next to it. Only the VRs in which at least one genome has five or more genes are tested and clustered (`--min_genes 5`), which are 46 of the 172 VRs; 18 of them have a q-value below 0.05. The file `00_SCRIPTS/functional_distribution_statistics.md` describes the test in more detail.

```bash
python3 00_SCRIPTS/functional_distribution_clustering.py \
        -g 02_RESULTS/GENESxSYNGCs_combined.txt \
        -s 02_RESULTS/SYNGCs_combined.txt \
        --species Undatipelagibacter \
        -d 02_RESULTS/Undatipelagibacter \
        -pw 6.27 \
        -ph 6.27 \
        --max_categories 11 \
        --remove_rna \
        --functions COG24_CATEGORY_ACC \
        --statistic max_expansion \
        --min_genes 5 \
        --num_clusters 6 \
        --legend_columns 7 \
        --font "Helvetica Neue"
```

{% include IMAGE path="images/functional_distribution_clustering.png" width="70" caption="Clustering of VRs based on their functional profile" %}

At the same time the script generates the related supplementary figure, showing the difference in distribution patterns between the backbone and variable regions, as well as the different pangenome graph artifacts. This is a useful sanity check that confirms the broad functional divergence between backbone and variable regions.

{% include IMAGE path="images/functional_distribution_by_artifact.png" width="50" %}

## Variable regions shared across genera

__Figure 3__ of the paper shows a variable region that the pangenome graphs of all six *Pelagibacterales* genera share. The script [pvr_finder.py](https://github.com/merenlab/Henoch_et_al_2026_pangenome_graphs/blob/main/00_SCRIPTS/pvr_finder.py) searches the combined tables of all genera for such regions in two steps. First, it compares the functional content of every region with every region of the other genera: a pair passes when the COG24 categories of their gene calls are similar enough (one minus their Hellinger distance is at least `--similarity-threshold`, here 0.75) and both regions have at least five SynGCs. Second, it compares the surroundings of the pairs that passed: a pair passes when the ten graph positions upstream and downstream of both regions share at least three COG24 functions. A candidate is a set of regions, one per genus, in which every pair passed both steps.

```bash
python3 00_SCRIPTS/pvr_finder.py \
        --similarity-threshold 0.75 \
        -g 02_RESULTS/GENESxSYNGCs_combined.txt \
        -s 02_RESULTS/SYNGCs_combined.txt \
        -r 02_RESULTS/REGIONS_combined.txt \
        -d 02_RESULTS/PVR \
        -pw 6.27 \
        -ph 6.27 \
        --max_categories 11 \
        --color_species Undatipelagibacter \
        --font "Helvetica Neue"
```

```no-copy
loaded 6 species: Atlantikopelagibacter (1 component), Coralipelagibacter (1 component), Fontibacterium (1 component), Pelagibacter (1 component), Undatipelagibacter (1 component), Xanthinipelagibacter (1 component) (1752 regions, 14774 SynGCs, 83349 gene calls)
warning: 219 of 219 RNA SynGCs have no Transfer_RNAs annotation; in the flanks and function lists they all count as one and the same function, 'RNA'
ORI (KOfam K02313) x position per species and component: Atlantikopelagibacter 1: 0, Xanthinipelagibacter 1: 0, Coralipelagibacter 1: 0, Fontibacterium 1: 0, Pelagibacter 1: 0, Undatipelagibacter 1: 0
02_RESULTS/PVR/region_distribution.tsv: 1727 rows
02_RESULTS/PVR/similar_regions.tsv: 276 rows
02_RESULTS/PVR/similar_flanks.tsv: 35285 rows
02_RESULTS/PVR/pvr_candidates.tsv: 1 rows
02_RESULTS/PVR/pvr_candidates.svg/.png: 1 candidates on 1 pages (pvr_candidates)
```

The search finds a single candidate, the variable region in __Figure 3__. For each genus, `02_RESULTS/PVR/pvr_candidates.tsv` lists the region, its size, its distance from the origin of replication (the DnaA SynGC, which is at the start of every graph since the workflow reoriented every genome to start with DnaA), and its functions:

|**genus**|**region**|**SynGCs**|**graph positions from the ORI**|
|:--|--:|--:|--:|
|*Atlantikopelagibacter*|10|176|146|
|*Coralipelagibacter*|28|199|177|
|*Fontibacterium*|48|240|248|
|*Pelagibacter*|52|552|190|
|*Undatipelagibacter*|32|978|209|
|*Xanthinipelagibacter*|14|175|130|

The script also draws the COG24 categories of the gene calls of the candidate region in every genus, colored the same way as the functional figures of *Undatipelagibacter* above:

{% include IMAGE path="images/pvr_candidates.png" width="70" caption="The COG24 categories of the gene calls of the variable region shared by six Pelagibacterales genera (Supplementary Figure 3 in the manuscript)." %}

## Metrics of the pangenome graph

The following command generates the results we used in the third chapter and especially all figures related to the pangenome graph metrics.

The script reads the per-region Complexity, Expansion, Diversity, Weight and Composite Variability Score values directly from the combined `REGIONS` table. These values are computed inside `anvi-pan-genome-graph` according to the mathematical definitions given in the next subsection. From this table the script produces three complementary outputs. (1) it ranks the variable regions with a Complexity above zero by their CVS (95 of the 172 VRs; the CVS of all others is zero, since a geometric mean is zero as soon as one of its terms is) and plots the ranked curve shown in the upper-left of __Figure 4__, together with a least-squares fit of an exponential decay to see whether the CVS values follow an exponential decrease. (2) it clusters the same variable regions by Complexity and Expansion using Ward linkage and cuts the resulting dendrogram into five groups, which correspond to the five topological categories shown at the bottom of __Figure 4__. (3) it plots the geometric and the arithmetic CVS of all 172 variable regions as ranked curves on a page of their own (__Supplementary Figure 11__).

```bash
python3 00_SCRIPTS/metrics_clustering.py \
        -r 02_RESULTS/REGIONS_combined.txt \
        --species Undatipelagibacter \
        -d 02_RESULTS/Undatipelagibacter \
        -pw 6.27 \
        -ph 5.45 \
        --num_clusters 5 \
        --font "Helvetica Neue"
```

The script includes, among other calculations, the calculation of the Pearson Correlation Coefficient (r), that we used to test a linear relationship between Complexity and Expansion. The test output will be directly printed in the terminal you used to run the script and will look like this.

```bash
Exponential fit of the Geometric CVS (95 VRs with a complexity above zero): CVS = 0.6716 * exp(-0.01897 * rank), R-squared = 0.930

n(VR) = 172

Descriptive stats (VR only):
        complexity  expansion_log
mean      0.071221       0.298389
median    0.035714       0.238046
std       0.120943       0.191309
min       0.000000       0.150190
max       0.750000       0.957470

Spearman rho = +0.547  (p = 8.04e-15)
Pearson  r   = +0.598  (p = 4.624e-18)
Bootstrap 95% CI for rho: [+0.412, +0.663]

--- OLS regression (VR only) ---
==============================================================================
                 coef    std err          t      P>|t|      [0.025      0.975]
------------------------------------------------------------------------------
Intercept      0.2310      0.014     16.964      0.000       0.204       0.258
complexity     0.9460      0.097      9.729      0.000       0.754       1.138
==============================================================================
R-squared = 0.358
```

The script will print the upper part of the paper's __Figure 4__. The lower part was generated from the visualized pangenome graph (and it will take a relatively long time to run, so beware).

{% include IMAGE path="images/metrics_clustering.png" width="70" %}

The second figure of the script, `metrics_clustering_cvs.png` (__Supplementary Figure 11__), shows the ranked geometric and arithmetic CVS of all variable regions, with a red background behind the VRs with a Complexity above zero and a turquoise background behind those with a Complexity of zero:

{% include IMAGE path="images/metrics_clustering_cvs.png" width="70" %}

The continuity and unimodality analysis of the CVS curve mentioned in the same chapter was performed with the following command. It tests whether the CVS values of the variable regions with a CVS above zero form one continuous distribution or fall into distinct groups, and does three things: a Hartigan's dip test for unimodality, a PELT changepoint analysis on the ranked CVS values, and a distribution fitting that compares a single log-normal distribution with Gaussian mixture models.

```bash
python3 00_SCRIPTS/cvs_continuity_analysis.py \
        -r 02_RESULTS/REGIONS_combined.txt \
        --species Undatipelagibacter \
        -d 02_RESULTS/Undatipelagibacter \
        -pw 6.27 \
        -ph 5.00 \
        --font "Helvetica Neue"
```

```no-copy
  CVS column  : composite_variability_score_geometric
  Regions     : 345
  variable    : 172
    CVS >  0  : 95  (analysed)
    CVS <= 0  : 77  (excluded)

======================================================================
  CVS CONTINUITY ANALYSIS
======================================================================

  Input: 95 variable regions with CVS > 0
  Range: 0.084 – 0.908
  Mean:  0.311  |  Median: 0.268

----------------------------------------------------------------------
  1. Hartigan's dip test for unimodality
----------------------------------------------------------------------
  Dip statistic : 0.0227
  P-value       : 0.9911
  Result        : No evidence for multimodality (unimodal)

----------------------------------------------------------------------
  2. PELT changepoint analysis (BIC penalty)
----------------------------------------------------------------------
  Penalty (BIC) : 4.55
  Changepoints  : 0
  Result        : No significant inflection point detected

----------------------------------------------------------------------
  3. Distribution fitting (log-normal vs. Gaussian mixtures)
----------------------------------------------------------------------
  Log-normal        : AIC = -112.75  |  BIC = -105.09
  GMM (1-component)  : AIC = -79.06  |  BIC = -73.95
  GMM (2-component)  : AIC = -108.94  |  BIC = -96.17
  GMM (3-component)  : AIC = -107.93  |  BIC = -87.50

  ΔAIC (2-component GMM − log-normal) : 3.81
  Result : Log-normal (single distribution) fits better

======================================================================

  Figure: 02_RESULTS/Undatipelagibacter/cvs_continuity.svg and .png
```

{% include IMAGE path="images/cvs_continuity.png" width="70" caption="Continuity of the CVS. (a) The CVS values of the variable regions with a CVS above zero, ranked from the highest; changepoints found by the PELT analysis would be marked as dashed lines. (b) The distribution of the CVS values with the fitted log-normal distribution. (c) The same distribution with the two-component Gaussian mixture model (solid) and its two components (dashed)." %}

### Complexity, expansion, weight, and diversity

This subsection gives the formal definitions of the four metrics we use, along with the supporting notation. You can safely skip ahead if you only want to run the pipeline; the math is here so that anyone who wants to reimplement them can do so directly from the equations. Every metric is computed from its region alone and lies between 0 and 1, so the metrics of different regions and different pangenome graphs can be compared directly.

- Let $\mathbb{N} = \lbrace n_1, n_2, \ldots, n_N \rbrace$ be the set of genomes in the dataset (more precisely, in the graph component the VR belongs to) and $N = \lvert \mathbb{N} \rvert$ its cardinality.

- Let $\mathbb{G} = \lbrace g_1, g_2, \ldots, g_G \rbrace$ be the set of genomes in which the VR is present and $G = \lvert \mathbb{G} \rvert$ its cardinality, with $\mathbb{G} \subseteq \mathbb{N}$.

- Let $\mathbb{S} = \lbrace s_1, s_2, \ldots, s_S \rbrace$ be the set of distinct synteny gene clusters (SynGCs) in the VR and $S = \lvert \mathbb{S} \rvert$ its cardinality, ordered such that $\lvert t(s_1) \rvert \leq \lvert t(s_2) \rvert \leq \cdots \leq \lvert t(s_S) \rvert$, where $t(s_i) \subseteq \mathbb{G}$ is the set of genomes that carry SynGC $s_i$.

- Let $e_i = \lvert h(g_i) \rvert$ be the number of genes contributed by genome $g_i \in \mathbb{G}$, where $h(g_i)$ is the set of genes of $g_i$ in the VR.

- Let $a_i$ be the allele of genome $n_i \in \mathbb{N}$: the set of the VR's SynGCs that $n_i$ carries, which is empty for a genome without the VR. A SynGC holds at most one gene of a genome, so the allele of a genome in $\mathbb{G}$ holds as many SynGCs as the genome contributes genes.

**Complexity (C)**: “How many distinct structural realizations (“paths”) occur from the supporting genome?” Answered by estimating the number of events leading to the degree of variation visible in the region. The SynGCs of the region are visited in the order of $\mathbb{S}$, starting with the ones that are carried by the fewest genomes. Every visited SynGC that includes at least one genome not already seen before counts as one additional degree of complexity, until every genome in $\mathbb{G}$ is covered. SynGCs that are carried by the same number of genomes are visited in the order in which the pangenome graph stores them. This order can change the result: in the *Undatipelagibacter* graph it does so for two of the 172 VRs, #92 and #186, where other orders would give a $Y$ larger by up to one and two, respectively.

$$
\begin{align}
    &X_0 = \emptyset,\quad Y = 0\\
    &\text{for } i = 1, 2, \ldots, S:\\
    &\quad \text{if}\ t(s_i) \not\subseteq X_{i-1}:\\
    &\qquad Y \leftarrow Y + 1,\quad X_i = X_{i-1} \cup t(s_i)\\
    &\quad \text{else}:\\
    &\qquad X_i = X_{i-1}
\end{align}
$$

The result $Y$ (`num_covering_syngcs` in `REGIONS.txt`) is decreased by one, which sets regions in which a single SynGC covers all genomes (such as backbone regions) to zero, and then divided by $N - 1$, so that the complexity reaches one when every genome needs a SynGC of its own.

$$
\begin{align}
    C = \frac{Y - 1}{N - 1}
\end{align}
$$

In a dataset with a single genome, $N - 1$ is zero, and the complexity is set to $C = 0$.

**Expansion (E)**: “How much gene content can be inserted in this variable region?” Answered by the number of genes of the genome with the most genes in the region (`max_expansion` in `REGIONS.txt`), on a log scale that reaches one at 100 genes. On this scale, regions of 1, 2, 5 and 10 genes stay apart (0.15, 0.24, 0.39 and 0.52), and so do regions of 10 and 100 genes.

$$
\begin{align}
    E = \min\Big(1, \frac{\ln(1 + \max(e_1, e_2, \ldots, e_G))}{\ln(1 + 100)}\Big)
\end{align}
$$

**Diversity (D)**: “How heterogeneous is the gene content across supporting genomes?” Answered by the graded haplotype diversity: the mean Jaccard distance between the alleles of two different genomes. Since a SynGC is a gene cluster in one synteny context, the alleles capture both gene content and gene order. A genome without the region has the empty allele, so whether a genome carries the region at all counts as variation too, while two genomes that both lack the region do not differ (their distance is zero).

$$
\begin{align}
    D = \frac{1}{N(N-1)} \sum_{i \neq j} \Big(1 - \frac{\lvert a_i \cap a_j \rvert}{\lvert a_i \cup a_j \rvert}\Big)
\end{align}
$$

Unlike Nei's haplotype diversity, which only asks whether two alleles are identical, $D$ counts how much two alleles differ, and it equals Nei's measure where the alleles share nothing. A backbone region has a single allele, so its diversity is zero.

**Weight (W)**: “How high is the variable region's impact?” Answered by describing the potential significance of a given VR within the genomic landscape through the fraction of genomes that carry it.

$$
\begin{align}
    W = \frac{G}{N}
\end{align}
$$

**Composite Variability Score (CVS)** “How _special_ is the variable region?” Answered by calculating the degree of genomic variation inside a given VR. We use the geometric mean to balance four different terms, requiring higher scores in all metrics to reach a high CVS score. Since all four metrics already lie between 0 and 1, they enter the CVS as they are, without any normalization.

$$
\begin{align}
    CVS = (C \cdot D \cdot E \cdot W)^{\frac{1}{4}}
\end{align}
$$

A region with a Complexity of zero therefore has a CVS of zero. `REGIONS.txt` also reports the arithmetic mean of the four metrics (`composite_variability_score_arithmetic`), which Supplementary Figure 11 shows next to the geometric one.

## Position-wise sequence comparisons around the highly divergent Skp gene

The volcano-shaped sequence similarity profile around region #152 in __Figure 5__ is one of the most interesting findings of our paper because it shows that what looks like a single highly variable gene at the pangenome graph level (the _Skp_ gene, which split into twelve distinct SynGCs) is actually the middle of a sequence similarity gradient. To regenerate the data for this we need to drop down to the underlying amino acid sequences and align them column-by-column across all 29 genomes.

We split this analysis into two runs of the same script because of an intermediate step that needs anvi'o programs. The first execution with the `--preprocess` flag scans the combined tables for the user-supplied region IDs (here `151 152 153 154 155 229 230 231 232 233`, which covers the envelope biogenesis operon and a few extra SynGCs on either side) and writes out a list of the conventional gene cluster IDs that those regions correspond to (`gene_clusters.txt` in the new folder `02_RESULTS/Undatipelagibacter/SIMILARITY-PER-POSITION`). Anvi'o's gene cluster export program expects GC IDs rather than SynGC or region IDs, so this preprocessing step is what bridges the pangenome graph world back into the conventional pangenome world.

```bash
python3 00_SCRIPTS/similarity_per_position.py \
        -g 02_RESULTS/GENESxSYNGCs_combined.txt \
        -s 02_RESULTS/SYNGCs_combined.txt \
        --species Undatipelagibacter \
        -d 02_RESULTS/Undatipelagibacter \
        --remove_rna \
        -f 151 152 153 154 155 229 230 231 232 233 \
        --preprocess
```

Running `anvi-get-sequences-for-gene-clusters` we can then export these gene clusters from the {% include ARTIFACT name='genomes-storage-db' %} and {% include ARTIFACT name='pan-db' %}. The `--split-output-per-gene-cluster` flag produces one FASTA file per gene cluster, each containing the amino acid sequences of every contributing genome aligned within that cluster.

This command requires us to leave the conda environment for `henoch_et_al_2026` and activate `anvio-dev` temporarly. While we are there, we also use the program {% include PROGRAM name="anvi-summarize" %} to summarize the pangenome, since several analyses below need the amino acid sequences of every gene in the *Undatipelagibacter* pangenome, which are in the gene clusters summary file:

```bash
# deactivate henoch_et_al_2026 and activate anvio-dev
conda deactivate
conda activate anvio-dev

# get the sequences of interest
anvi-get-sequences-for-gene-clusters -p 01_DATA/Undatipelagibacter/03_PAN/Undatipelagibacter-PAN.db \
                                     -g 01_DATA/Undatipelagibacter/03_PAN/Undatipelagibacter-GENOMES.db \
                                     --gene-cluster-ids-file 02_RESULTS/Undatipelagibacter/SIMILARITY-PER-POSITION/gene_clusters.txt \
                                     --split-output-per-gene-cluster \
                                     -O 02_RESULTS/Undatipelagibacter/SIMILARITY-PER-POSITION/

# summarize the pangenome
anvi-summarize -p 01_DATA/Undatipelagibacter/03_PAN/Undatipelagibacter-PAN.db \
               -g 01_DATA/Undatipelagibacter/03_PAN/Undatipelagibacter-GENOMES.db \
               -o 02_RESULTS/Undatipelagibacter/PAN-SUMMARY

# decompress the key summary file
gzip -d 02_RESULTS/Undatipelagibacter/PAN-SUMMARY/Undatipelagibacter_gene_clusters_summary.txt.gz

# deactivate anvio-dev and activate henoch_et_al_2026
conda deactivate
conda activate henoch_et_al_2026
```

A second execution of the script without the `--preprocess` flag reads these per-cluster FASTA files back in and computes the average pairwise amino acid identity (AAI) at each column of the alignment, using BioPython's pairwise comparison routines. The script then orders the SynGCs along the genomic axis and concatenates their per-position AAI values into the single curve plotted in __Figure 5__. Positions in conserved SynGCs end up at the high end of the curve (~97% on average for the flanking operons), positions in the _Skp_ gene drop to the floor (~40%), and positions in the genes neighboring _Skp_ within the same operon take intermediate values, producing the characteristic volcano pattern.

```bash
python3 00_SCRIPTS/similarity_per_position.py \
        -g 02_RESULTS/GENESxSYNGCs_combined.txt \
        -s 02_RESULTS/SYNGCs_combined.txt \
        --species Undatipelagibacter \
        -d 02_RESULTS/Undatipelagibacter \
        --remove_rna \
        -pw 6.27 \
        -ph 3.23 \
        -f 151 152 153 154 155 229 230 231 232 233 \
        --xlim 1285 1315 1649 1679 \
        --font "Helvetica Neue"
```

The `--xlim` parameter limits the plot to the synteny positions 1285 to 1315 and 1649 to 1679.

{% include IMAGE path="images/similarity_per_position.png" width="80" caption="The amino acid seuqence identity across graph nodes around Skp" %}

We also included _SurA_ in region 232 on the right side of the plot here. It will be of importance later in the workflow.

The same procedure can in principle be applied to any other variable region of interest by simply changing the `-f` argument to the desired region IDs, which makes this a generic recipe for inspecting fine-grained sequence variation within and around any region the pangenome graph flags as variable.

The prediction of the protein structures in the upper-part of __Figure 5__ was carried out on an high performance computing cluster with Colabfold and are not part of this reproducible workflow. In case you want to still reproduce these structures, all amino acid sequences for the genes in region #152 are included in `02_RESULTS/Undatipelagibacter/SIMILARITY-PER-POSITION/position_1300_aa.fa` and instructions on how to run Colabfold can be found [here](https://github.com/sokrypton/colabfold).

An onine, ready-to-use version of Colabfold is also available [here](https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/AlphaFold2.ipynb).

## Diving into the Skp rabbit hole

The observation below compelled us to investigate what maintains the extremely high variability of the Skp gene and divergence gradient around it by considering the envelope biogenesis operon that encodes skip, as well as the genes flank this operon:

{% include IMAGE path="images/Figure_5.png" width="80" caption="The envelope biogenesis operon and its surroundings." %}

To gain deeper insights into the evolutionary forces and mechanisms that maintain what we see here, we formally tested recombination rates in this region as well as the signal for epistatic co-selection with immediate partners of Skp (such as BamA and LptD), as well as those genes that generally encoded functions related to cell envelope but encoded elsewhere in the genome. These analyses required us to perform phylogenomics and phylogenetic anlayses the *Undatipelagibacter* genomes and each gene in the operons shown above, and the following sections will walk you though our reproducible bioinformatics workflow.

### Phylogenomics of *Undatipelagibacter*

To calculate a high-resolution tree for *Undatipelagibacter*, we used the same 165 alphaproteobacterial single-copy core genes used in Freel et al. in the study titled "*[New SAR11 isolate genomes and global marine metagenomes resolve ecologically relevant units within the Pelagibacterales](https://doi.org/10.1038/s41467-025-67043-6)*", following the reproducible workflow [here](https://merenlab.org/data/sar11-phylogenomics/).

Our workflow below uses the {% include ARTIFACT name="contigs-db" %} files the pangenome graph workflow generated for *Undatipelagibacter*, downloads the {% include ARTIFACT name="hmm-source" %} for 165 alphaproteobacterial SCGs, annotates the *Undatipelagibacter* {% include ARTIFACT name="contigs-db" %} files with them, extracts a superalignmet of SCGs, and computes a tree.

---

We first downloaded the alphaproteobacterial SCGs used to calculate the global tree described in Freel et al. ([2025](https://doi.org/10.1038/s41467-025-67043-6)):

```bash
# activate the anvio-dev environment
conda deactivate
conda activate anvio-dev

# Download the hmm-source
curl https://merenlab.org/data/sar11-phylogenomics/files/Alphaproteobacterial_SCGs.tar.gz \
     -o 02_RESULTS/Undatipelagibacter/Alphaproteobacterial_SCGs.tar.gz

# unpack it into the 02_RESULTS/Undatipelagibacter directory
tar -zxvf 02_RESULTS/Undatipelagibacter/Alphaproteobacterial_SCGs.tar.gz -C 02_RESULTS/Undatipelagibacter

# give it a better name (in two steps, so that this also works on
# file systems that ignore upper and lower case, such as on macOS)
mv 02_RESULTS/Undatipelagibacter/Alphaproteobacterial_SCGs 02_RESULTS/Undatipelagibacter/ALPHAPROTEOBACTERIAL_SCGs_tmp
mv 02_RESULTS/Undatipelagibacter/ALPHAPROTEOBACTERIAL_SCGs_tmp 02_RESULTS/Undatipelagibacter/ALPHAPROTEOBACTERIAL_SCGs

# get rid of the archive
rm -rf 02_RESULTS/Undatipelagibacter/Alphaproteobacterial_SCGs.tar.gz
```

Next, we ran the anvi'o the {% include ARTIFACT name="hmm-source" %} on all *Undatipelagibacter* {% include ARTIFACT name="contigs-db" %} files to identify alphaproteobacterial SCGs in them, which took about 5 seconds per genome:

```bash
for genome in 01_DATA/Undatipelagibacter/02_CONTIGS/*db
do
    anvi-run-hmms -c $genome \
                  -H 02_RESULTS/Undatipelagibacter/ALPHAPROTEOBACTERIAL_SCGs \
                  --num-threads 8 \
                  --just-do-it
done
```

Having the `ALPHAPROTEOBACTERIAL_SCGs` as an HMM source (here is making sure using one of the genomes as an example),

```bash
anvi-db-info 01_DATA/Undatipelagibacter/02_CONTIGS/HIMB122_contigs.db

DB Info (no touch)
===============================================
Database Path ................................: 01_DATA/Undatipelagibacter/02_CONTIGS/HIMB122_contigs.db
description ..................................: [Not found, but it's OK]
db_type ......................................: contigs (variant: unknown)
version ......................................: 25


(...)

AVAILABLE HMM SOURCES
===============================================
* 'ALPHAPROTEOBACTERIAL_SCGs' (165 models with 165 hits)
* 'Archaea_76' (76 models with 32 hits)
* 'Bacteria_71' (71 models with 70 hits)
* 'Protista_83' (83 models with 3 hits)
* 'Ribosomal_RNA_16S' (3 models with 1 hit)
* 'Ribosomal_RNA_18S' (1 model with 0 hits)
* 'Transfer_RNAs' (68 models with 30 hits)
```

We next generated a super-alignment for each genome where 165 genes are aligned and concatenated across all genomes (which took about 3.5 minutes):

```bash
# create a directory in 02_RESULTS/Undatipelagibacter to store
# phylogenomics related data
mkdir -p 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER-PHYLOGENOMICS/

anvi-get-sequences-for-hmm-hits --external-genomes 01_DATA/Undatipelagibacter/external-genomes.txt \
                                -o 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER-PHYLOGENOMICS/UNDATIPELAGIBACTER-ALPHASCGs-AA-RAW.fa \
                                --hmm-source ALPHAPROTEOBACTERIAL_SCGs \
                                --return-best-hit \
                                --get-aa-sequences \
                                --concatenate
```

Trimmed columns with excessive gaps:

```
trimal -in  02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER-PHYLOGENOMICS/UNDATIPELAGIBACTER-ALPHASCGs-AA-RAW.fa \
       -out 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER-PHYLOGENOMICS/UNDATIPELAGIBACTER-ALPHASCGs-AA.fa \
       -gt 0.50
```

And ran IQTREE to calculate the final tree for genomes:

{:.warning}
While working on our manuscript, we re-ran the reproducible workflow you are reading many many times. And it became clear to us that in some cases the phylogenomics analysis of the *Undatipelagibacter* genomes will yield ever slightly different trees (most likely as a by product of the maximum likelihood calculations -- when the starting trees chance, the final output after so many iterations also change in tiny amounts). Slight changes in the initial genome trees will give you slightly different numbers after thousands of permutations in downstream analyses on this page, especially Skp co-selection tests below. Please note that none of the trees we came up with changed any of our conclusions or significance scores since the differences were quite minmal. The tree we show at the end of this section is the one that gave us the outputs you have on this page and in our manuscript. Your clone of our repository already contains this tree, so you can skip the IQ-TREE command and the renaming below to keep it; if you run them, your own tree replaces it.

```bash
iqtree -s 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER-PHYLOGENOMICS/UNDATIPELAGIBACTER-ALPHASCGs-AA.fa \
       -m LG+F+R10 \
       -T 10 \
       -ntmax 25 \
       --alrt 1000 \
       -B 1000
```

Once this is over, we renamed the resulting tree file to a more meaningful name, `UNDATIPELAGIBACTER-ALPHASCGs.newick`,

```
mv 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER-PHYLOGENOMICS/UNDATIPELAGIBACTER-ALPHASCGs-AA.fa.treefile \
   02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER-PHYLOGENOMICS/UNDATIPELAGIBACTER-ALPHASCGs.newick
```

The contents of which looked like this:

```
(HIMB1636:0.0000000000,((((HIMB1662:0.0118970319,(((((((((HIMB1611:0.0002041950,
HIMB1758:0.0000454806)100/100:0.0190053597,HIMB140:0.0207728621)93.4/80:0.0017847779,(HIMB1631:0.0000010071,
HIMB1577:0.0000010071)100/100:0.0170933715)55.6/49:0.0011398196,HIMB122:0.0207795817)91.8/54:0.0012058051,
(((HIMB1701:0.0288632093,(HIMB1488:0.0138007147,
HIMB1506:0.0181221759)100/100:0.0092017968)88.4/91:0.0017886426,HIMB1765:0.0239986100)99.9/99:0.0022802003,
((((HIMB1559:0.0000449924,HIMB1597:0.0000232832)100/100:0.0201886834,
HIMB1685:0.0160488381)30.4/64:0.0021402168,HIMB1491:0.0163949758)99.8/100:0.0023990863,
HIMB1593:0.0162260190)100/100:0.0044711633)100/93:0.0021587921)33.7/39:0.0007595650,(HIMB1573:0.0207812742,
HIMB1513:0.0197513716)100/89:0.0048692726)100/100:0.0018978532,HIMB1507:0.0179176815)97.1/92:0.0011867815,
((HIMB1770:0.0000223961,HIMB1493:0.0000010071)78.4/97:0.0000222314,
HIMB1518:0.0000225166)100/100:0.0190052747)100/100:0.0024828410,
HIMB1723:0.0193562676)100/100:0.0043161000)100/100:0.0129138393,(HIMB1702:0.0000010071,
HIMB1556:0.0000010071)77.3/96:0.0000224041)76.2/97:0.0000223125,HIMB1526:0.0000010071):0.0000010071,
HIMB1552:0.0000000000):0.0000000000,HIMB1641:0.0000000000);
```

### Recovery and phylogenetics of Skp Genes

To recover Skp gene sequences, we used a small Python script ([export_skp_gene_aa_seqs.py](https://github.com/merenlab/Henoch_et_al_2026_pangenome_graphs/blob/main/00_SCRIPTS/export_skp_gene_aa_seqs.py); available to you in your `00_SCRIPTS` directory). Skp is so divergent that the pangenome splits it into twelve gene clusters, which share one synteny position in the pangenome graph (1300). The script reads every gene cluster at this position from the combined `SYNGCs` table, and takes the amino acid sequence of each genome from the gene clusters summary of the pangenome that we generated with {% include PROGRAM name="anvi-summarize" %} earlier. Since we only need genome names to be able to compare the phylogeny of the Skp genes to the phylogenomics of the *Undatipelagibacter* genomes, the deflines are the genome names. Running it in the `henoch_et_al_2026` environment the following way,

```bash
# activate the henoch_et_al_2026 environment
conda deactivate
conda activate henoch_et_al_2026

python3 00_SCRIPTS/export_skp_gene_aa_seqs.py \
        -s 02_RESULTS/SYNGCs_combined.txt \
        --species Undatipelagibacter \
        --gene_clusters_summary 02_RESULTS/Undatipelagibacter/PAN-SUMMARY/Undatipelagibacter_gene_clusters_summary.txt \
        --synteny_position 1300 \
        -o 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER_SKP_GENES_AA_UNALIGNED.fa
```

generated `02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER_SKP_GENES_AA_UNALIGNED.fa` with the following terminal output:

```no-copy
Synteny position 1300: 12 gene clusters (GC_00001473, GC_00001565, GC_00001767, GC_00001956, GC_00002031, GC_00002096, GC_00002140, GC_00002436, GC_00003046, GC_00003063, GC_00003530, GC_00003553)
Sequences of 29 of the 29 genomes of the pangenome written to 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER_SKP_GENES_AA_UNALIGNED.fa
```

You can also see these twelve gene clusters as the Skp region in the interactive interface for pangenome graphs, where you can select them and download their sequences as well.

We created a directory to store Skp phylogeny-related output files:

```bash
# activate the anvio-dev environment
conda deactivate
conda activate anvio-dev

mkdir -p 02_RESULTS/Undatipelagibacter/SKP-PHYLOGENETICS
```

We then aligned these sequences using `muscle`,

```bash
muscle -align 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER_SKP_GENES_AA_UNALIGNED.fa \
       -output 02_RESULTS/Undatipelagibacter/SKP-PHYLOGENETICS/UNDATIPELAGIBACTER_SKP_GENES_AA_RAW.fa
```

Trimmed excessive gaps,

```bash
trimal -in 02_RESULTS/Undatipelagibacter/SKP-PHYLOGENETICS/UNDATIPELAGIBACTER_SKP_GENES_AA_RAW.fa \
       -out 02_RESULTS/Undatipelagibacter/SKP-PHYLOGENETICS/UNDATIPELAGIBACTER_SKP_GENES_AA.fa \
       -gt 0.50
```

Ran IQTREE the same way before:

{:.warning}
The same story here, but for the Skp tree. If you have read the previous warning, you can move on. Otherwise, here is the full story: while working on our manuscript, we re-ran the reproducible workflow you are reading many many times. And it became clear to us that in some cases the phylogenetic analysis of the Skp genes will yiled ever slightly different trees. Slight changes in the initial genome trees will give you slightly different numbers after thousands of permutations in downstream analyses on this page, especially Skp co-selection tests below. These chances don't change anything in our conclusions or results. The tree we show at the end of this section is the one that gave us the outputs you have on this page and in our manuscript. Your clone of our repository already contains this tree, so you can skip the IQ-TREE command and the renaming below to keep it; if you run them, your own tree replaces it.

```
iqtree -s 02_RESULTS/Undatipelagibacter/SKP-PHYLOGENETICS/UNDATIPELAGIBACTER_SKP_GENES_AA.fa \
       -m LG+F+R10 \
       -T 10 \
       -ntmax 25 \
       --alrt 1000 \
       -B 1000
```

And finally renamed the resulting tree file to a more meaningful name, `UNDATIPELAGIBACTER_SKP_GENES_AA.newick`,

```
mv 02_RESULTS/Undatipelagibacter/SKP-PHYLOGENETICS/UNDATIPELAGIBACTER_SKP_GENES_AA.fa.treefile \
   02_RESULTS/Undatipelagibacter/SKP-PHYLOGENETICS/UNDATIPELAGIBACTER_SKP_GENES_AA.newick
```

The contents of which looked like this:

```
(HIMB1611:0.0000009999,HIMB1758:0.0000009999,((HIMB1701:1.2619068191,(((HIMB1488:0.3684843613,
HIMB1506:0.5104581566)99.8/100:0.7692153756,(HIMB1573:1.2062199200,((HIMB1493:0.0000000000,
HIMB1770:0.0000000000):0.0000009999,
HIMB1518:0.0000009999)100/100:1.0766187870)21/58:0.1732654759)83.8/28:0.1782225825,(((HIMB1723:1.2338594011,
((((((HIMB1526:0.0000000000,HIMB1702:0.0000000000):0.0000000000,HIMB1641:0.0000000000):0.0000000000,
HIMB1556:0.0000000000):0.0000000000,HIMB1636:0.0000000000):0.0000009999,
HIMB1552:0.0000009999)95.7/100:0.1224369287,HIMB1662:0.0624588805)99.8/100:0.8478127644)84/70:0.2848387812,
(HIMB1577:0.0000009999,HIMB1631:0.0000009999)99.9/100:0.7753206115)80.5/44:0.1104650033,
(HIMB1507:1.2333064913,(HIMB122:1.4655400346,(HIMB1765:0.6809665475,((HIMB1491:0.7111908639,
HIMB1593:0.8625826671)82.6/86:0.1460514329,((HIMB1559:0.0000009999,HIMB1597:0.0000009999)100/100:0.5759415060,
HIMB1685:0.4357596406)77.5/88:0.1665260879)83.6/85:0.2338848816)93.2/97:0.3660286827)79.8/66:0.2654700355)79.5/32:0.1309950984)78.5/20:0.1114828022)63.7/27:0.1041435336)22/27:0.0788559791,
(HIMB1513:0.3603175719,HIMB140:0.6516970372)97.2/97:0.4668011354)100/100:1.2413225480);
```

### Testing the phylogenetic congruence between Skp genes and Undatipelagibacter genomes

Using the data generated in the previous two steps, we implemented a Phython script ([skp_genome_phylogenetic_congruence.py](https://github.com/merenlab/Henoch_et_al_2026_pangenome_graphs/blob/main/00_SCRIPTS/skp_genome_phylogenetic_congruence.py), available to you under the scripts directory) to test whether Skp divergence mirrors genome ancestry, and if yes, to what extent by asking the following questions:

* Are genome-wide and Skp patristic distances congruent?

* Do per-branch Skp substitutions scale with genome-wide divergence?

Both questions are answered by running the script in the `henoch_et_al_2026` environment the following way,

```bash
# activate the henoch_et_al_2026 environment
conda deactivate
conda activate henoch_et_al_2026

python3 00_SCRIPTS/skp_genome_phylogenetic_congruence.py \
        --genome_tree 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER-PHYLOGENOMICS/UNDATIPELAGIBACTER-ALPHASCGs.newick \
        --skp_tree 02_RESULTS/Undatipelagibacter/SKP-PHYLOGENETICS/UNDATIPELAGIBACTER_SKP_GENES_AA.newick \
        --skp_alignment 02_RESULTS/Undatipelagibacter/SKP-PHYLOGENETICS/UNDATIPELAGIBACTER_SKP_GENES_AA.fa \
        -d 02_RESULTS/Undatipelagibacter \
        -pw 6.27 \
        -ph 6.27 \
        --font "Helvetica Neue"
```

will produces the terminal output below with statistics,


```no-copy
29 genomes, Skp alignment of 168 columns
Genome-wide vs Skp patristic distances (406 genome pairs): Pearson r = 0.809, Spearman r = 0.422, Mantel p < 0.0001 (49,999 permutations)
Per-branch Skp substitutions vs genome-wide branch length (52 branches): Spearman r = 0.893, Pearson r = 0.830
```

and generate the following output figure:

{% include IMAGE path="images/skp_genome_phylogenetic_congruence.png" width="70" caption="Skp divergence versus the genome phylogeny. The top row addresses whether genome-wide and Skp pairwise distances agree, and the bottom row addresses whether per-branch Skp substitutions scale with genome-wide divergence. (a) Pairwise patristic distance on the genome tree versus on the Skp gene tree, with a least-squares guide line. (b) Mantel permutation test. (c) Tanglegram of the genome tree (left) and the Skp gene tree (right). (d) Skp amino-acid substitutions inferred on each branch of the genome tree by Fitch parsimony, versus that branch's genome-wide length (substitutions/site). (e) The genome tree with each branch colored by its inferred number of Skp substitutions (Supplementary Figure 8 in the manuscript)." %}

Overall, this result shows that Skp divergence tracks genome ancestry to a large degree, and even though Skp is quite variable across the *Undatipelagibacter* (down to 25% amino-acid identity), it does accumulate substitutions on each lineage in proportion to that lineage's genome-wide divergence given the phylogenomic tree for *Undatipelagibacter* genomes (Spearman r = 0.89), and its pairwise divergences correlate significantly with genome-wide distances (Mantel *p* < 1e-4).

Both tests support vertical signal in Skp, and the stronger, metric-robust evidence is per-branch: the number of Skp substitutions mapped onto each genome-tree branch scales tightly with the genome-wide divergence within the branch (Spearman r = 0.89, Pearson r = 0.83, highly concordant results that indicate this is not an artifact of a few long branches). The pairwise distance test between the two trees corroborates this with a significant but moderate monotonic correlation (Spearman ρ = 0.42, Mantel p < 1e-4; Pearson r = 0.81). The gap between the two distance metrics reflects the clade's structure: genome-wide distances are strongly bimodal (as we have a tight cluster of near-identical genomes plus a band of divergent pairs (see Panel e)), so both trees agree confidently on deep splits while concording only weakly on the fine ordering among the divergent majority. But the vertical signal for Skp appears to be real and strongest at deeper divergences, rather than a uniform tight tracking of every pairwise relationship.

More eloquent and likely more up-to-date description of what this shows is in the manuscript.

### Analyzing gene-level signatures of the Skp-operon divergence and a within-population test for staggered recombination.

The purpose of this analysis was to shed light on whether the volcano-shaped divergence pattern in the envelope biogenesis operon (that contained the Skp gene) was a result of staggered recombination, or by gradual in-place divergence.

For this, we needed to export a slighlty larger genomic context that exceeded the envelope biogenesis operon itself. Thus, we exported the genomic loci between the TrpD gene (SynGC `GC_00000545_1`; graph order 1291) to DnaE (SynGC `GC_00001037_1`; graph order 1308) using the anvi'o program {% include PROGRAM name="anvi-export-pan-subgraph" %} first to get a {% include ARTIFACT name="contigs-db" %} file that contains the sequence between these two nodes from each genome. Running this script this way,


```
# activate the anvio-dev environment
conda deactivate
conda activate anvio-dev

anvi-export-pan-subgraph -p 01_DATA/Undatipelagibacter/06_PANGRAPH/Undatipelagibacter-PAN-GRAPH.db \
                         -e 01_DATA/Undatipelagibacter/external-genomes.txt \
                         --graph-nodes GC_00000545_1,GC_00001037_1 \
                         -o 02_RESULTS/Undatipelagibacter/SKP-EXTENDED-LOCI
```

will generate the following terminal output,

```no-copy
WARNING
===============================================
The pan database is being initialized without a genomes storage.

Pan Graph DB ................................................: Initialized: 01_DATA/Undatipelagibacter/06_PANGRAPH/Undatipelagibacter-PAN-GRAPH.db (v. 21)
Pangenome graph database .....................: Undatipelagibacter
Pan graph database ...........................: 01_DATA/Undatipelagibacter/06_PANGRAPH/Undatipelagibacter-PAN-GRAPH.db
Nodes to export ..............................: GC_00000545_1, GC_00001037_1
Gene caller ids ..............................: Kept as they are to match the source contigs databases
Loci .........................................: 
    - 746 to 763 (17 genes) for HIMB122
    - 747 to 764 (17 genes) for HIMB140
    - 775 to 792 (17 genes) for HIMB1488
    - 766 to 783 (17 genes) for HIMB1491
    - 717 to 734 (17 genes) for HIMB1493
    - 791 to 808 (17 genes) for HIMB1506
    - 740 to 757 (17 genes) for HIMB1507
    - 747 to 764 (17 genes) for HIMB1513
    - 718 to 735 (17 genes) for HIMB1518
    - 731 to 748 (17 genes) for HIMB1526
    - 731 to 748 (17 genes) for HIMB1552
    - 764 to 781 (17 genes) for HIMB1556
    - 810 to 827 (17 genes) for HIMB1559
    - 787 to 804 (17 genes) for HIMB1573
    - 722 to 739 (17 genes) for HIMB1577
    - 731 to 748 (17 genes) for HIMB1593
    - 799 to 816 (17 genes) for HIMB1597
    - 772 to 789 (17 genes) for HIMB1611
    - 723 to 740 (17 genes) for HIMB1631
    - 720 to 737 (17 genes) for HIMB1636
    - 728 to 745 (17 genes) for HIMB1641
    - 710 to 727 (17 genes) for HIMB1662
    - 746 to 763 (17 genes) for HIMB1685
    - 748 to 765 (17 genes) for HIMB1701
    - 740 to 757 (17 genes) for HIMB1702
    - 754 to 771 (17 genes) for HIMB1723
    - 769 to 786 (17 genes) for HIMB1758
    - 715 to 732 (17 genes) for HIMB1765
    - 730 to 747 (17 genes) for HIMB1770

✓ export_pan_subgraph.py took 0:07:32.539213
```

and a bunch of ouptput files files (i.e., {% include ARTIFACT name="contigs-db" text="contigs-dbs" %} and FASTA files for each locus) under the directory `02_RESULTS/Undatipelagibacter/SKP-EXTENDED-LOCI`.

Then, we used the program {% include PROGRAM name="anvi-get-sequences-for-gene-calls" %} the following way,

```bash
for contigs_db in 02_RESULTS/Undatipelagibacter/SKP-EXTENDED-LOCI/*db
do
    name=$(basename $contigs_db .db)
    anvi-get-sequences-for-gene-calls -c 02_RESULTS/Undatipelagibacter/SKP-EXTENDED-LOCI/$name.db \
                                      -o 02_RESULTS/Undatipelagibacter/SKP-EXTENDED-LOCI/$name-locus-genes.fa \
                                      --defline '{contigs_db_project_name}_{gene_caller_id}'
done
```

Which exported individual gene sequences from the {% include ARTIFACT name="contigs-db" %} files for downstream analyses of dN/dS calculations and more.

Here, we generated a simpler representation of the genes in the loci we exported above in the context of the graph to make it easier to develop scripts that can track the order of indivdiual genes and their annotations for visualization purposes. Running it the following way,

```bash
# activate the henoch_et_al_2026 environment
conda deactivate
conda activate henoch_et_al_2026

python3 00_SCRIPTS/skp_operon_export_locus_map.py \
        -s 02_RESULTS/SYNGCs_combined.txt \
        --species Undatipelagibacter \
        --anchor_left GC_00000545_1 \
        --anchor_right GC_00001037_1 \
        -d 02_RESULTS/Undatipelagibacter
```

generated this terminal output,

```no-copy
Anchor nodes: GC_00000545_1 .. GC_00001037_1
Synteny positions: 1291 .. 1308 (18 positions, 31 SynGCs)
Variable positions: 1300 (Skp), 1303 (CdsA)
Wrote 02_RESULTS/Undatipelagibacter/SKP_LOCUS_MAP.txt
```

and the content of this file looked like this:

|**synteny_position**|**syngc_node**|**gene_cluster_id**|**region_type**|**num_genomes**|**gene**|
|--:|:--|:--|:--|--:|:--|
|1291|GC_00000545_1|GC_00000545|backbone|29|TrpD|
|1292|GC_00001094_1|GC_00001094|backbone|29|TrpC|
|1293|GC_00000509_1|GC_00000509|backbone|29|LexA|
|1294|GC_00000679_1|GC_00000679|backbone|29|GlnS|
|1295|GC_00000577_1|GC_00000577|backbone|29|LpxB|
|1296|GC_00000598_1|GC_00000598|backbone|29|LpxI|
|1297|GC_00001138_1|GC_00001138|backbone|29|LpxA|
|1298|GC_00000668_1|GC_00000668|backbone|29|LpxD|
|1299|GC_00001015_1|GC_00001015|backbone|29|FabA|
|1300|GC_00001473_1|GC_00001473|variable|7|Skp|
|1300|GC_00001565_1|GC_00001565|variable|6|Skp|
|1300|GC_00001767_1|GC_00001767|variable|3|Skp|
|1300|GC_00001956_1|GC_00001956|variable|2|Skp|
|1300|GC_00002031_1|GC_00002031|variable|2|Skp|
|1300|GC_00002096_1|GC_00002096|variable|2|Skp|
|1300|GC_00002140_1|GC_00002140|variable|2|Skp|
|1300|GC_00002436_1|GC_00002436|variable|1|Skp|
|1300|GC_00003046_1|GC_00003046|variable|1|Skp|
|1300|GC_00003063_1|GC_00003063|variable|1|Skp|
|1300|GC_00003530_1|GC_00003530|variable|1|Skp|
|1300|GC_00003553_1|GC_00003553|variable|1|Skp|
|1301|GC_00000909_1|GC_00000909|backbone|29|BamA|
|1302|GC_00000933_1|GC_00000933|backbone|29|Dxr|
|1303|GC_00001286_1|GC_00001286|variable|25|CdsA|
|1303|GC_00001760_1|GC_00001760|variable|3|CdsA|
|1303|GC_00003583_1|GC_00003583|variable|1|CdsA|
|1304|GC_00000734_1|GC_00000734|backbone|29|UppS|
|1305|GC_00001005_1|GC_00001005|backbone|29|Frr|
|1306|GC_00000888_1|GC_00000888|backbone|29|Tsf|
|1307|GC_00000746_1|GC_00000746|backbone|29|RpsB|
|1308|GC_00001037_1|GC_00001037|backbone|29|DnaE|

---

Then, we went all the way back to our original goal here, and implemented a Python script ([skp_operon_recombination.py](https://github.com/merenlab/Henoch_et_al_2026_pangenome_graphs/blob/main/00_SCRIPTS/skp_operon_recombination.py); available to you in your `00_SCRIPTS` directory), that codon-aligns every gene across the locus exporded above and computes (1) position by position the mean and full per-pair distribution of amino-acid identity (and its bimodality), (2) synonymous versus nonsynonymous divergence, and (3) the identity of each consensus alleles to the codon identity in each genome to test whether the volcano-shaped divergence pattern reflects 'a population-wide mixture of alleles consistent with staggered recombination' or forms 'a uniform gradual divergence' pattern.

Running the script the following way (where `--operon_start_x`, `--operon_end_x` and `--skp_x` are the synteny positions of LpxB and UppS, the first and the last gene of the operon, and of Skp in the locus map above),

```bash
python3 00_SCRIPTS/skp_operon_recombination.py \
        --locus_dir 02_RESULTS/Undatipelagibacter/SKP-EXTENDED-LOCI \
        --locus_map 02_RESULTS/Undatipelagibacter/SKP_LOCUS_MAP.txt \
        --genome_tree 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER-PHYLOGENOMICS/UNDATIPELAGIBACTER-ALPHASCGs.newick \
        --operon_start_x 1295 \
        --operon_end_x 1304 \
        --skp_x 1300 \
        -d 02_RESULTS/Undatipelagibacter \
        -pw 6.27 \
        -ph 9.40 \
        --font "Helvetica Neue"
```

will generate the following output in the terminal,

```no-copy
29 genomes, 18 synteny positions in the locus
Operon (1295..1304): LpxB, LpxI, LpxA, LpxD, FabA, Skp, BamA, Dxr, CdsA, UppS; Skp at 1300

Mean AAI: flank genes 97.0%, operon genes 71.5%, Skp 39.7%
Genes with bimodal pairwise identity: LpxB, LpxI, LpxA, Skp, BamA, Dxr, CdsA, UppS
Mean pS (synonymous), flanks vs Skp: 0.245 vs 0.515
Mean pN (non-synonymous), flanks vs Skp: 0.015 vs 0.363
Mean dN/dS (where estimable), flanks vs Skp: 0.059 vs 0.561
Mean identity to consensus, flanks vs Skp: 98.1% vs 54.6%

gene        region   AAI%    pN      pS     dN/dS    bimodality
TrpD        flank    97.1  0.013  0.140   0.089   0.498
TrpC        flank    98.0  0.009  0.118   0.093   0.408
LexA        flank    99.1  0.004  0.170   0.026   0.317
GlnS        flank    96.5  0.016  0.172   0.087   0.357
LpxB        OPERON   90.5  0.049  0.278   0.113   0.907
LpxI        OPERON   88.4  0.061  0.284   0.132   0.926
LpxA        OPERON   87.9  0.066  0.375   0.104   0.869
LpxD        OPERON   80.9  0.110  0.435   0.169   0.342
FabA        OPERON   88.2  0.079  0.562   0.076   0.377
Skp         OPERON   39.7  0.363  0.515   0.561   0.896
BamA        OPERON   59.4  0.254  0.592   0.246   0.902
Dxr         OPERON   58.7  0.253  0.557   0.285   0.898
CdsA        OPERON   51.0  0.307  0.549   0.387   0.721
UppS        OPERON   70.7  0.179  0.552   0.194   0.808
Frr         flank    95.0  0.031  0.493   0.038   0.371
Tsf         flank    96.1  0.020  0.339   0.045   0.322
RpsB        flank    97.2  0.016  0.335   0.035   0.251
DnaE        flank    97.2  0.013  0.193   0.060   0.493

Observations:

(a) Averaged profile. Mean pairwise amino-acid identity (AAI) is 97% across the flank genes, 72%
over the operon and 40% at Skp; the gene with the lowest mean AAI is Skp (40%). On its own this
averaged profile cannot tell staggered recombination from gradual in-place divergence; panels (b) to
(e) look below the average.

(b) Per-pair profiles. At Skp the genome pairs range from 25% to 100% identity, with a pair-to-pair
spread (standard deviation) of 16.0%, 14.4 times the mean spread of the flank genes (1.1%). Gradual
in-place divergence predicts uniformly intermediate pairs, with a spread as small as at the flanks;
staggered recombination predicts very different pairs, with a much larger spread.

(c) Per-gene bimodality. 8 of the 18 locus genes have a bimodal pairwise-identity distribution
(Sarle's coefficient above 0.56): 8 of the 10 operon genes and 0 of the 8 flank genes (LpxB, LpxI,
LpxA, Skp, BamA, Dxr, CdsA, UppS). Skp's coefficient is 0.90, so its distribution is bimodal.
Bimodality (pairs splitting into a high-identity 'native' group and a low-identity 'imported' group
rather than forming one intermediate cluster) is the split expected under recombination.

(d) Synonymous vs non-synonymous. From the flanks to Skp, pN goes from 0.015 to 0.363 (23.9 times)
and pS from 0.245 to 0.515 (2.1 times); dN/dS is 0.06 at the flanks and 0.56 at Skp. Both rise into
the valley (more than 2 times the flank mean), consistent with a divergent DNA tract imported
wholesale (recombination).

(e) Per-genome mosaic. Mean identity to the per-gene consensus is 55% at Skp, lower than at the
flanks (98%), and its genome-to-genome spread (standard deviation) is 9.6% at Skp, 13.4 times the
mean spread of the flank genes (0.7%). Whether the divergent alleles form contiguous, genome-
specific blocks with staggered boundaries (the signature of a recombination mosaic) is read from the
heatmap.
```

and create the following figure that describe the analysis results here:

{% include IMAGE path="images/skp_operon_recombination.png" width="70" caption="Gene-level signatures of the Skp-operon divergence valley and a within-population test for staggered recombination. In every panel the operon that encodes Skp is shaded and theSkp gene is marked with a dashed line. (a) Mean pairwise amino-acid identity (AAI) at each gene. (b) The same profile drawn for each individual genome pair with the mean overlaid. (c) Distribution of the 406 pairwise AAI values at each gene; red numbers indicate when Sarle's bimodality coefficient exceeds 5/9. (d) Mean pairwise proportion of nonsynonymous differences per gene (Nei-Gojobori). (e) Heatmap of each genome's allele identity to the per-gene consensus sequence where genomes are ordered by the genome phylogeny (Supplementary Figure 6 in the manuscript)." %}

### Testing recombination events across the contiguous Skp locus at nucleotide, sub-gene resolution

We implemented a Python script ([skp_operon_recombination_breakpoints.py](https://github.com/merenlab/Henoch_et_al_2026_pangenome_graphs/blob/main/00_SCRIPTS/skp_operon_recombination_breakpoints.py); also available to you in your `00_SCRIPTS` directory) to perform position-aware recombination tests to quantify whether or not homologous recombination has shaped the locus. The script generates uses a sliding-window DNA identity profile across alignments, generates a [four-gamete](https://en.wikipedia.org/wiki/Four-gamete_test) incompatibility landscape, calculates a pairwise [homoplasy index (PHI, Φ<sub>w</sub>)](https://pmc.ncbi.nlm.nih.gov/articles/PMC1456386/) permutation test, and performs an incompatibility-versus-distance analysis.

Running the script the following way (which will take a few minutes, since it aligns the 29 loci with FAMSA and saves the whole-locus alignment as `SKP_LOCUS_ALIGNED.fa`, which the co-import control below reuses),


```bash
python3 00_SCRIPTS/skp_operon_recombination_breakpoints.py \
        --locus_dir 02_RESULTS/Undatipelagibacter/SKP-EXTENDED-LOCI \
        --locus_map 02_RESULTS/Undatipelagibacter/SKP_LOCUS_MAP.txt \
        --operon_start_x 1295 \
        --operon_end_x 1304 \
        --skp_x 1300 \
        -d 02_RESULTS/Undatipelagibacter \
        -pw 6.27 \
        -ph 6.27 \
        --font "Helvetica Neue"
```

will generate the following terminal output,

```no-copy
Aligning the 29 loci with FAMSA (a few minutes) ...
29 genomes, whole-locus alignment of 19,304 columns, 3,169 informative biallelic sites

Mean incompatibility (4-gamete), all sites: 0.358
Operon informative sites: 2091 (alignment columns 3,943..13,516); flank informative sites: 1078
PHI (whole locus), observed vs null mean: 0.3357 vs 0.3576, p = 0.0001 (9,999 permutations)
PHI within operon: 0.3626, p = 0.0001
PHI within flanks: 0.2841, p = 0.0001

Some theory to keep in mind when interpreting results: low PHI & small p suggests that nearby sites
are more compatible than chance, which suggests recombination. High PHI or a non-significant p do
not necessarily prove the absence of recombination, especially with few informative sites. The
incompatibility-vs-distance data are also important: a rising trend is the hallmark of
recombination, while a flat line suggests clonal divergence. Also keep in mind that this is all
contemporary wisdom, not fact.

Observations:

(a) Divergence profile. Mean pairwise nucleotide identity is 76.2% over the operon, lower than
across the flanks (94.5%). Its lowest point (57.2%, alignment position 10,850) lies within the
operon, in the BamA gene.

(b) Where conflict concentrates. Mean 4-gamete incompatibility per site is 0.36 over the operon,
higher than across the flanks (0.28). Such conflict comes from recombination or from recurrent
mutation.

(c) PHI test. Across the whole locus the observed PHI (0.336) is lower than the permutation null
mean (0.358; p = 0.0001): nearby sites are more compatible than chance, the signature of
recombination. Tested separately, the operon (PHI = 0.363, p = 0.0001) and the flanks (PHI = 0.284,
p = 0.0001): both show the signal on their own, so it is not confined to one part of the locus.

(d) Incompatibility vs. distance. Mean incompatibility is 0.37 between the closest site pairs and
0.24 between the farthest (first and last fifth of the 30 distance bins), with its maximum (0.39) at
about 4,797 bp. Over the distance bins it falls with distance, the opposite of the rising trend
expected under recombination (Pearson r = -0.88, p < 0.0001).
```

A note on (d): the falling trend does not argue against recombination. The operon spans about 9.6 kb of the alignment, so no two sites more than 10 kb apart lie both within the operon, and pairs of sites within the operon are the most incompatible ones (0.39 on average, against 0.34 between operon and flank sites and 0.30 between flank sites). The farthest distance bins therefore hold only the less incompatible pairs. Within the operon alone, incompatibility shows no significant trend with distance (Pearson r = -0.27, p = 0.14 over 30 distance bins), so (d) is not informative for this locus, while the PHI test (c) is.

And will generate the figure below for the Skp-encoding operon and its broader flanking genomic context:

{% include IMAGE path="images/skp_operon_recombination_breakpoints.png" width="70" caption="Formal recombination tests across the contiguous Skp locus at nucleotide, sub-gene resolution. (a) Mean pairwise nucleotide identity in a 201-bp sliding window along the locus, resolving the divergence valley within and across genes. (b) Genealogical-conflict landscape: for each informative site, the mean 4-gamete incompatibility with its neighboring sites, positioned along the locus. (c) The pairwise homoplasy index (PHI / Φ<sub>w</sub>) test for recombination. The histogram is the null distribution of Φ<sub>w</sub> under 9,999 random permutations of site order; the red line is the observed value. (d) Mean 4-gamete incompatibility between pairs of informative sites as a function of the distance separating them. (Supplementary Figure 7 in the manuscript)." %}


### Testing the existence (or lack thereof) the epistatic co-selection signal centered on Skp

This analysis required us to work with every single single-copy core gene in the *Undatipelagibacter* pangenome, which is why we summarized the pangenome with the program {% include PROGRAM name="anvi-summarize" %} in the section on [position-wise sequence comparisons](#position-wise-sequence-comparisons-around-the-highly-divergent-skp-gene): its gene clusters summary file holds the sequences of every gene of every gene cluster in the pangenome.

Then, we implemented yet another Python script ([skp_operon_coselection.py](https://github.com/merenlab/Henoch_et_al_2026_pangenome_graphs/blob/main/00_SCRIPTS/skp_operon_coselection.py) -- also available to you in your `00_SCRIPTS` directory) to finally test the other side of the medallion: whether the Skp divergence can be explained by epistatic co-selection. The script maps substitutions in each gene onto the genome phylogeny we generated previously, and quantifies (while controlling for genome-wide divergence rate) the dN/dS selection gradient across the operon, the rate-independent co-divergence of each gene with Skp (both within the operon and, genome-wide, across all core single-copy genes), and the enrichment of Skp's co-divergence partners for cell-envelope functions, to test whether the valley is shaped by epistatic co-selection centered on Skp.

Running the script the following way (which will take a loooong time to generate genome-wide null values, which the script saves as `SKP_GENOMEWIDE_CODIVERGENCE_NULL.txt` and reuses on later runs with the same inputs), where `--lptd_clusters` are the six gene clusters of LptD and `--bama_cluster` the gene cluster of BamA,

```bash
python3 00_SCRIPTS/skp_operon_coselection.py \
        --locus_dir 02_RESULTS/Undatipelagibacter/SKP-EXTENDED-LOCI \
        --locus_map 02_RESULTS/Undatipelagibacter/SKP_LOCUS_MAP.txt \
        --genome_tree 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER-PHYLOGENOMICS/UNDATIPELAGIBACTER-ALPHASCGs.newick \
        --skp_alignment 02_RESULTS/Undatipelagibacter/SKP-PHYLOGENETICS/UNDATIPELAGIBACTER_SKP_GENES_AA.fa \
        --gene_clusters_summary 02_RESULTS/Undatipelagibacter/PAN-SUMMARY/Undatipelagibacter_gene_clusters_summary.txt \
        --operon_start_x 1295 \
        --operon_end_x 1304 \
        --skp_x 1300 \
        --lptd_clusters GC_00001389 GC_00001401 GC_00002133 GC_00002143 GC_00003270 GC_00003324 \
        --bama_cluster GC_00000909 \
        -d 02_RESULTS/Undatipelagibacter \
        -pw 6.27 \
        -ph 9.40 \
        --font "Helvetica Neue"
```

will produce the following output in the terminal,

```no-copy
29 genomes, 18 synteny positions in the locus
Computing the genome-wide null: the partial co-divergence with Skp of every core single-copy gene (a few minutes) ...

Mean dN/dS, flanks vs operon vs Skp: 0.059 vs 0.227 vs 0.561
Mean co-divergence with Skp, flanks vs operon (without Skp): 0.201 vs 0.551

gene        region   dN/dS    co-divergence-with-Skp (partial)
TrpD        flank    0.089    +0.382
TrpC        flank    0.093    -0.010
LexA        flank    0.026    +0.069
GlnS        flank    0.087    +0.306
LpxB        OPERON   0.113    +0.346
LpxI        OPERON   0.132    +0.210
LpxA        OPERON   0.104    +0.209
LpxD        OPERON   0.169    +0.608
FabA        OPERON   0.076    +0.734
Skp         OPERON   0.561    +1.000 <- Skp itself
BamA        OPERON   0.246    +0.833
Dxr         OPERON   0.285    +0.747
CdsA        OPERON   0.387    +0.684
UppS        OPERON   0.194    +0.585
Frr         flank    0.038    +0.283
Tsf         flank    0.045    +0.200
RpsB        flank    0.035    +0.035
DnaE        flank    0.060    +0.341

Operon vs flank co-divergence with Skp (Mann-Whitney, greater): U = 63, p = 0.0039

Core single-copy genes in the genome-wide null: 917
Envelope genes in the null (COG category M): 67 / 917 (7.3%)
Envelope fraction in the top decile: 20.9% (vs 7.3% overall)
Envelope enrichment in the top decile (hypergeometric): p = 6.89e-06
Envelope vs other co-divergence (Mann-Whitney): p = 7.89e-07
Envelope vs rate-matched peers (Wilcoxon): median 60th percentile, p = 2.42e-02
LptD: partial co-divergence +0.638, 73rd percentile vs rate-matched peers
BamA: partial co-divergence +0.842, 100th percentile vs rate-matched peers

Top 10 genome-wide Skp co-divergence partners:
    GC_00000720  partial +0.78  (no COG annotation)
    GC_00000741  partial +0.77  Pyridoxal 5'-phosphate homeostasis protein YggS, UPF000
    GC_00000949  partial +0.76  Leucyl-tRNA synthetase (LeuS) (PDB:6LPF)
    GC_00000933  partial +0.76  1-deoxy-D-xylulose 5-phosphate reductoisomerase (Dxr) (
    GC_00000533  partial +0.76  Chromosome segregation protein Spo0J, contains ParB-lik
    GC_00000574  partial +0.76  Lipopolysaccharide export LptBFGC system, permease prot [envelope]
    GC_00000800  partial +0.73  4-hydroxy-L-threonine phosphate dehydrogenase PdxA (Pdx
    GC_00001015  partial +0.72  3-hydroxymyristoyl/3-hydroxydecanoyl-(acyl carrier prot
    GC_00000943  partial +0.72  Outer membrane protein assembly factor BamD, BamD/ComL  [envelope]
    GC_00000742  partial +0.71  Uroporphyrinogen-III decarboxylase HemE (HemE) (PDB:2DG

Observations:

(a) Selection gradient. Mean pairwise dN/dS is 0.06 across the flank genes (0.03 to 0.09), 0.19
across Skp's operon neighbors and 0.56 at Skp; the highest value of the locus is at Skp (0.56). No
locus gene has dN/dS above 1, the signature of classical positive selection. Within the operon,
dN/dS falls with the distance from Skp (Spearman rho = -0.34, p = 0.3403): no significant gradient
centered on Skp.

(b) Co-divergence with Skp. Skp's operon neighbors co-diverge with Skp more than the flank genes do
(mean partial Spearman +0.55 vs +0.20, controlling for genome-wide branch length). The one-sided
Mann-Whitney test (operon > flanks) gives p = 0.0039, significant at 0.05.

(c) Co-varying block. Mean pairwise co-divergence is +0.48 among the operon genes and +0.26 between
operon and flank genes (higher within the operon). Within the operon, co-divergence falls with the
distance between genes (Spearman rho = -0.65, permutation p = 0.0002 for a decay): a significant
distance decay, as expected if staggered recombination decouples neighbors.

(d) Do the two signals agree? Across the 18 locus genes, co-divergence with Skp and dN/dS are
positively correlated (Spearman rho = +0.72, p = 0.0007, significant); without Skp itself, whose co-
divergence with itself is 1 by definition, they are positively correlated (Spearman rho = +0.67, p =
0.0033, significant).

(e) Functional identity. Genome-wide, the 67 envelope genes (COG category M) co-diverge with Skp
more than the 850 other core genes (median partial +0.23 vs +0.12; one-sided Mann-Whitney p <
0.0001, significant). They make up 20.9% of Skp's top-decile partners vs 7.3% of all core genes
(hypergeometric p < 0.0001, a significant enrichment). LptD ranks above 99% and BamA above all of
the core genes.

(f) Rate control. Against the 15 non-envelope genes closest to each in substitution count, the
envelope genes reach a median percentile of 60, above the 50 expected from rate alone (one-sided
Wilcoxon p = 0.0242); LptD and BamA reach the 73rd and 100th percentiles. So the envelope signal is
not explained by evolutionary rate alone.
```

and create the following figure that summarize the results here:

{% include IMAGE path="images/skp_operon_coselection.png" width="70" caption="Selection and co-divergence across the Skp locus and genome-wide. Operon-internal analyses (a-d) use the per-gene codon alignments of all locus genes with amino-acid substitutions mapped onto each branch of the genome tree by Fitch parsimony, and the genome-wide analyses (e-f) apply the same test to all single-copy core genes. Throughout, 'co-divergence with Skp' indicates the partial Spearman correlation between the per-branch substitutions of a given gene and Skp, while controlling for genome-wide branch length. In a-d the operon is shaded and Skp is marked. (a) Mean pairwise dN/dS (Nei-Gojobori) at each locus gene. (b) Each gene's rate-controlled co-divergence with Skp. (c) Pairwise co-divergence among all locus genes. (d) dN/dS versus co-divergence with Skp, one point per gene. (e) Genome-wide partial co-divergence with Skp for envelope-biogenesis genes (COG category M; n = 67) versus all other single-copy core genes (n = 850), with Skp's outer-membrane clients LptD and BamA overlaid. (f) Each envelope gene's percentile rank for co-divergence with Skp among the non-envelope genes closest to it in substitution count. (Supplementary Figure 9 in the manuscript)." %}

### Ruling out co-import: is the within-operon co-divergence a recombination artifact?

The co-selection test above shows that the operon genes co-diverge with Skp far more than the flanking genes do, which we read as a *local* co-selection signal centered on Skp. But in theory, there is also a mechanical alternative, and anyone who is well-versed in recombination will wonder about "**what if** a single homologous-recombination tract simply carried several neighboring operon genes into the same lineages *at once*?". While it is unlikey for anyone who is aware of the extent of diversity stuck in the environmental populations of Pelagibacteriales, it is a meaningful consideration given that the previous section already shows that this locus recombines pervasively.

The conventional population genetics wisdom tells us that genes that are *co-imported* on the same *tract* would co-vary on exactly the same branches of the genome tree for a purely physical reason (i.e., 'shared transfer') rather than reasons we claim (i.e., 'shared selection'). Therefore, it is a good idea to investigate this possibility to justify any claim that suggests the likelihood of proximity-based co-selection.

This is quite a difficult task though for other reasons. This control needs a per-genome, per-branch call of whether each gene is *native* or *imported*, assigned to the specific branch on which the import happened, together with the contiguous tracts that carried it. Such a summary is not available to us so far, and it would be lazy to manufacture a hand-picked identity cutoff to cut that corner. Our recombination analyses so far produced a continuous consensus-identity matrix and a four-gamete/PHI landscape, but neither is a *per-allele* call. So we first needed to generate the missing data for any co-import control. Luckily there is [ClonalFrameML](https://doi.org/10.1371/journal.pcbi.1004041) to save the day, an established recombination-mosaic caller. ClonalFrameML could reconstruct the imported DNA segments, identifying both the evolutionary branch where each import occurred, *and* the contiguous tract that was transferred in theory. This also means that imported regions are defined by the model's own reconstruction, which is much safer compared to us choosing an arbitrary identity cutoff to define what should be considered what is transferred and what is not.

ClonalFrameML is part of the `henoch_et_al_2026` conda environment we created at the beginning.

The analysis itself is a single Python script ([skp_operon_coimport_control.py](https://github.com/merenlab/Henoch_et_al_2026_pangenome_graphs/blob/main/00_SCRIPTS/skp_operon_coimport_control.py); also available to you in your `00_SCRIPTS` directory) which calls `ClonalFrameML` from the `henoch_et_al_2026` environment. It reuses the exact co-divergence machinery from the co-selection script (Fitch parsimony onto the genome tree, then the rate-controlled partial Spearman), but then runs `ClonalFrameML` on the cached whole-locus nucleotide alignment using the genome tree as the clonal genealogy, maps the reconstructed import tracts back onto the branches of the genome tree by matching bipartitions, and then recomputes its co-divergence with Skp *after removing the branches on which that gene and Skp were co-imported* (i.e., the "clonal residual"). And it does this for each operon gene.

The logic here is that if the operon co-divergence was merely a co-import artifact, it should be identical to its flanks once shared-import branches are removed. As position-independent positive controls, the script also measures LptD and SurA (which is 195K away from Skp in the genome). Since both genes are encoded far outside the locus, they cannot be carried by the same recombination event and are therefore unaffected by this control by definition. If either control were to change, it would suggest that the branch assignments are incorrect.

The control also needs the amino acid sequences of SurA, which we recovered with a small script that we describe in more detail [below](#connecting-two-divergence-valleys-do-skp-and-sura-co-evolve-beyond-the-genome):

```bash
python3 00_SCRIPTS/export_sura_gene_aa_seqs.py \
        -s 02_RESULTS/SYNGCs_combined.txt \
        --species Undatipelagibacter \
        --gene_clusters_summary 02_RESULTS/Undatipelagibacter/PAN-SUMMARY/Undatipelagibacter_gene_clusters_summary.txt \
        --synteny_position 1664 \
        -o 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER_SURA_GENES_AA_UNALIGNED.fa
```

This is how we ran the script:

```bash
python3 00_SCRIPTS/skp_operon_coimport_control.py \
        --locus_dir 02_RESULTS/Undatipelagibacter/SKP-EXTENDED-LOCI \
        --locus_map 02_RESULTS/Undatipelagibacter/SKP_LOCUS_MAP.txt \
        --genome_tree 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER-PHYLOGENOMICS/UNDATIPELAGIBACTER-ALPHASCGs.newick \
        --locus_alignment 02_RESULTS/Undatipelagibacter/SKP_LOCUS_ALIGNED.fa \
        --gene_clusters_summary 02_RESULTS/Undatipelagibacter/PAN-SUMMARY/Undatipelagibacter_gene_clusters_summary.txt \
        --sura_seqs 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER_SURA_GENES_AA_UNALIGNED.fa \
        --operon_start_x 1295 \
        --operon_end_x 1304 \
        --skp_x 1300 \
        --lptd_clusters GC_00001389 GC_00001401 GC_00002133 GC_00002143 GC_00003270 GC_00003324 \
        -d 02_RESULTS/Undatipelagibacter \
        -pw 6.27 \
        -ph 6.27 \
        --font "Helvetica Neue"
```

And it produced the following output in the terminal:

```no-copy
Running ClonalFrameML on the whole-locus alignment ...
Import tracts (ClonalFrameML): 58 reconstructed tracts, written to 02_RESULTS/Undatipelagibacter/SKP_COIMPORT_TRACTS.txt
ClonalFrameML R/theta, 1/delta, nu: 0.006144, 0.000194, 0.03397
Locus-scale (19 kb) ClonalFrameML parameter estimates are noisy; treat R/theta, delta and nu as
indicative, not precise. fastGEAR is the locus-appropriate alternative if these look unstable.
Skp imported on 18 genome-tree branches
Null iterations / seed: 999 / 1

Operon genes vs co-import control (co-divergence with Skp):
gene     observed   clonal-residual   drop     co-imp br   emp_p    verdict
LpxB     +0.346     +0.535          -0.190     4       0.998   survives
LpxI     +0.210     +0.478          -0.268     6       1.000   survives
LpxA     +0.209     +0.449          -0.240     6       0.992   survives
LpxD     +0.608     +0.814          -0.205    11       0.998   survives
FabA     +0.734     +0.863          -0.129    16       0.998   survives  <- next to Skp
BamA     +0.833     +0.902          -0.069    18       0.966   survives  <- next to Skp
Dxr      +0.747     +0.756          -0.009    18       0.514   survives
CdsA     +0.684     +0.811          -0.127    18       0.967   survives
UppS     +0.585     +0.792          -0.207    17       0.988   survives
Operon block co-divergence, observed vs clonal: +0.551 vs +0.711 (flanks +0.201)
Fraction of operon co-divergence attributable to co-import: -29%

Partners outside the locus (co-import-immune positive control):
SurA  : observed +0.820   clonal +0.820   (immune, as expected)
LptD  : observed +0.661   clonal +0.661   (immune, as expected)

Observations:

(a) Operon co-divergence, observed vs clonal residual. Across the 9 operon genes other than Skp,
mean co-divergence with Skp is +0.55 observed and +0.71 after removing the branches on which each
gene was co-imported with Skp (higher; flank mean +0.20). The clonal residual stays above 1.5 times
the flank mean, so the operon signal is not explained by shared physical transfer.

(b) The genes next to Skp, which can ride the same tracts and are therefore treated as at risk, not
as controls. FabA: observed +0.73, clonal residual +0.86, co-imported with Skp on 16 branches, p =
0.998; BamA: observed +0.83, clonal residual +0.90, co-imported with Skp on 18 branches, p = 0.966.

(c) Partners outside the locus. SurA and LptD are not part of the exported locus, so no locus tract
can cover them; their co-divergence with Skp is SurA +0.82 (above the flank mean), LptD +0.66 (above
the flank mean). Their co-divergence with Skp is unchanged by construction, so it cannot come from
co-import within this locus.

(d) Mechanism. ClonalFrameML reconstructs 58 imported tracts across the lineages (R/theta = 0.00614,
nu = 0.034); Skp is imported on 18 branches. These per-lineage tracts, not an identity cutoff,
define co-import. 9 of 9 operon genes keep their co-divergence with Skp after co-import removal (no
significant drop against random branch removal at 0.05, or a clonal residual above 1.5 times the
flank mean).
```

and creates the following figure that summarizes the result:

{% include IMAGE path="images/skp_operon_coimport_control.png" width="70" caption="Ruling out co-import as the source of the within-operon co-divergence with Skp. (a) The observed co-divergence of each operon gene with Skp (partial Spearman, controlling for genome-wide branch length) versus the clonal residual computed after removing the branches on which that gene and Skp were co-imported, with the flank mean drawn as a dotted line. (b) The fraction of each gene's Skp co-divergence attributable to co-import (observed minus clonal, as a percentage of observed); the Skp-adjacent genes FabA and BamA are highlighted in red. Negative values mean the co-divergence is if anything higher once co-imported branches are removed. (c) The two dispersed partners SurA (~195 kb from Skp) and LptD, both encoded outside the locus, whose clonal residual equals their observed co-divergence, i.e. they are immune to the control by construction. (d) The per-lineage map of ClonalFrameML-reconstructed imported tracts, with genomes ordered by the genome phylogeny and the operon (light) and Skp (dark) columns shaded, so the mechanism is legible. (Supplementary Figure 10 in the manuscript)." %}

Here is what we learn from this: removing the branches on which each operon gene was co-imported with Skp does *not* weaken the co-divergence signal within the operon. Instead, it makes the signal even stronger as the average operon–Skp co-divergence increases from 0.55 to 0.71 in the clonal residual, while the flanking genes remain low at 0.20 as expected. This means that the sequence divergence in none of the operon genes can be explained simply as artifacts of being imported together with Skp, including FabA and BamA, the two genes immediately adjacent to Skp that were the most likely to have shared the same recombination tract. Co-divergence scores for FabA goes from 0.73 to 0.86, and for BamA goes from 0.83 to 0.90 with Skp after removing the shared co-import branches. The two external functional partners, SurA and LptD, serve as controls because they lie outside the locus and therefore cannot be co-imported on the same DNA segment. As expected, neither changes after the control is applied.

Together, these results show that co-import on shared recombination tracts cannot explain the observed co-divergence: the operon genes still co-diverge with Skp on the branches on which they were not imported together with it, as expected if they evolve under shared functional selection. This control does not rule out every role of recombination, though: within the operon, co-divergence decays with the distance between genes (observation (c) of the co-selection analysis above), which staggered recombination would also produce.

{:.notice}
As with the other permutation-based analyses on this page, rerunning the upstream IQ-TREE step to reconstruct the gene/genome phylogenies can produce small changes in final trees and slightly alter the reported values without affecting this conclusion.

While what can be explained by recombination is an endless pit thanks to decades of research, this concludes our journey with it for now.

### Connecting two divergence valleys: do Skp and SurA co-evolve beyond the genome?

The co-selection analysis above points a genome-wide process around the cell envelope. But we also wanted to REALLY establish some direct insights into this co-divergence patterns around cell envelope related genes so far we gleaned through summary statistics. Somewhere else in the pangenome graph, between `GC_00001256_1` (LptF) and `GC_00000656_1` (Gmk), we found another volcano-shaped divergence gradient with very low Expansion and very high Complexity value on the graph, just like the region that encoded Skp.

The floor of this second divergence valley was the periplasmic chaperone **SurA** (synteny position 1664 in the graph). The very interesting thing is that Skp and SurA are two parallel periplasmic chaperone pathways that escort outer-membrane proteins from the Sec translocon to the BamA assembly machine, so SurA is the *natural* gene to which we can ask a much sharper question: **is the co-evolutionary signal between Skp and SurA stronger than the signal between either of them and the genome phylogeny?** Because if the answer to that qeustion turns out to be a clear yes, then we would be able to confirm that the shared selective regime on the chaperone pathway encoded by two functionally analogous/linked genes such as Skp and SurA that are encoded so far apart in each genome gene trees track each other beyond their shared ancestory dictates.

As for Skp, we recovered all the genes for SurA with a small Python script ([export_sura_gene_aa_seqs.py](https://github.com/merenlab/Henoch_et_al_2026_pangenome_graphs/blob/main/00_SCRIPTS/export_sura_gene_aa_seqs.py); available to you in your `00_SCRIPTS` directory), the SurA counterpart of `export_skp_gene_aa_seqs.py`, which reads the {% include PROGRAM name="anvi-summarize" %} outout and reports a FASTA file of amino acids. We already ran this script before the [co-import control](#ruling-out-co-import-is-the-within-operon-co-divergence-a-recombination-artifact) above, the following way,

```bash
python3 00_SCRIPTS/export_sura_gene_aa_seqs.py \
        -s 02_RESULTS/SYNGCs_combined.txt \
        --species Undatipelagibacter \
        --gene_clusters_summary 02_RESULTS/Undatipelagibacter/PAN-SUMMARY/Undatipelagibacter_gene_clusters_summary.txt \
        --synteny_position 1664 \
        -o 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER_SURA_GENES_AA_UNALIGNED.fa
```

which generated `02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER_SURA_GENES_AA_UNALIGNED.fa` (one sequence per genome with the genome name as the defline, in the exact format of `02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER_SKP_GENES_AA_UNALIGNED.fa`) with the following terminal output for SurA:

```no-copy
Synteny position 1664: 10 gene clusters (GC_00001413, GC_00001571, GC_00001708, GC_00001888, GC_00001921, GC_00002223, GC_00002883, GC_00002942, GC_00003139, GC_00003473)
Sequences of 29 of the 29 genomes of the pangenome written to 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER_SURA_GENES_AA_UNALIGNED.fa
```

We then put the SurA file through the same `muscle` -> `trimal` -> IQ-TREE pipeline we used for Skp:

```bash
# activate the anvio-dev environment
conda deactivate
conda activate anvio-dev

mkdir -p 02_RESULTS/Undatipelagibacter/SURA-PHYLOGENETICS

# align
muscle -align 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER_SURA_GENES_AA_UNALIGNED.fa \
       -output 02_RESULTS/Undatipelagibacter/SURA-PHYLOGENETICS/UNDATIPELAGIBACTER_SURA_GENES_AA_RAW.fa

# trim excessive gaps
trimal -in 02_RESULTS/Undatipelagibacter/SURA-PHYLOGENETICS/UNDATIPELAGIBACTER_SURA_GENES_AA_RAW.fa \
       -out 02_RESULTS/Undatipelagibacter/SURA-PHYLOGENETICS/UNDATIPELAGIBACTER_SURA_GENES_AA.fa \
       -gt 0.50

# compute the gene tree
iqtree -s 02_RESULTS/Undatipelagibacter/SURA-PHYLOGENETICS/UNDATIPELAGIBACTER_SURA_GENES_AA.fa \
       -m LG+F+R10 \
       -T 10 \
       -ntmax 25 \
       --alrt 1000 \
       -B 1000

# rename the tree to a meaningful name
mv 02_RESULTS/Undatipelagibacter/SURA-PHYLOGENETICS/UNDATIPELAGIBACTER_SURA_GENES_AA.fa.treefile \
   02_RESULTS/Undatipelagibacter/SURA-PHYLOGENETICS/UNDATIPELAGIBACTER_SURA_GENES_AA.newick
```

{:.warning}
As with the genome and Skp trees, re-running IQ-TREE here can yield ever so slightly different SurA trees from one run to the next (a by-product of the maximum-likelihood search), with correspondingly tiny changes in the numbers below; none of them alter the conclusion. Your clone of our repository already contains the SurA tree that gave us the outputs on this page, so you can skip the `iqtree` command and the renaming of the tree file in the block above to keep it; if you run them, your own tree replaces it.

Finally, we implemented a Python script ([skp_sura_genome_tree_congruence.py](https://github.com/merenlab/Henoch_et_al_2026_pangenome_graphs/blob/main/00_SCRIPTS/skp_sura_genome_tree_congruence.py); available to you in your `00_SCRIPTS` directory) that compares the Skp gene tree, the SurA gene tree and the *Undatipelagibacter* genome tree against one another. For each of the three pairwise relationships (Skp-SurA, Skp-genome, SurA-genome) it runs the same two complementary tests used earlier for Skp vs. the genome: (1) a Mantel permutation test on the trees' pairwise patristic distances, and (2) the rate-controlled per-branch co-divergence (mapping each gene's amino-acid substitutions onto every branch of the genome tree by Fitch parsimony, then taking the Spearman correlation between genes).

It then runs the two "beyond the genome" tests that actually answer the question: a **partial Mantel test** of Skp vs SurA holding the genome distance matrix fixed, and the **partial Spearman** of the Skp and SurA per-branch substitutions controlling for genome-wide branch length. For the visualization, every tree is first re-rooted *de novo* at its midpoint and only then are its internal nodes rotated to untangle the tanglegrams (since rooting and rotation change only the drawing, never the statistic, since distances and substitution counts are invariant to such trickery). Running this script the following way,

```bash
# activate the henoch_et_al_2026 environment
conda deactivate
conda activate henoch_et_al_2026

python3 00_SCRIPTS/skp_sura_genome_tree_congruence.py \
        --genome_tree 02_RESULTS/Undatipelagibacter/UNDATIPELAGIBACTER-PHYLOGENOMICS/UNDATIPELAGIBACTER-ALPHASCGs.newick \
        --skp_tree 02_RESULTS/Undatipelagibacter/SKP-PHYLOGENETICS/UNDATIPELAGIBACTER_SKP_GENES_AA.newick \
        --sura_tree 02_RESULTS/Undatipelagibacter/SURA-PHYLOGENETICS/UNDATIPELAGIBACTER_SURA_GENES_AA.newick \
        --skp_alignment 02_RESULTS/Undatipelagibacter/SKP-PHYLOGENETICS/UNDATIPELAGIBACTER_SKP_GENES_AA.fa \
        --sura_alignment 02_RESULTS/Undatipelagibacter/SURA-PHYLOGENETICS/UNDATIPELAGIBACTER_SURA_GENES_AA.fa \
        -d 02_RESULTS/Undatipelagibacter \
        -pw 6.27 \
        -ph 4.00 \
        --font "Helvetica Neue"
```

produces the following terminal output,

```no-copy
29 genomes

Pairwise congruence (patristic distances, Mantel):
  Skp vs SurA: Spearman r = 0.737, Pearson r = 0.916, Mantel p < 0.0001
  Skp vs genome: Spearman r = 0.422, Pearson r = 0.809, Mantel p < 0.0001
  SurA vs genome: Spearman r = 0.447, Pearson r = 0.812, Mantel p < 0.0001
  Skp vs SurA | genome (partial Mantel): partial r = 0.662, p < 0.0001 (49,999 permutations)

Per-branch co-divergence (genome tree, Fitch, 55 branches):
  Skp vs SurA substitutions: Spearman r = 0.975
  Skp vs genome branch length: Spearman r = 0.903
  SurA vs genome branch length: Spearman r = 0.919
  Skp vs SurA | genome rate (partial): partial r = 0.869

Is the Skp-SurA signal stronger than either gene vs the genome?
  Patristic: Skp-SurA (0.74) is higher than both Skp-genome (0.42) and SurA-genome (0.45).
  Per-branch: Skp-SurA (0.98) is higher than both Skp-genome (0.90) and SurA-genome (0.92).
  Beyond the genome, Skp and SurA still co-vary significantly (partial Mantel r = 0.66, p < 0.0001; per-branch partial r = 0.87).
```

and the following figure:

{% include IMAGE path="images/skp_sura_genome_tree_congruence.png" width="80" caption="Skp, SurA, and genome co-evolution. (a-c) Pairwise tanglegrams between the three trees, each re-rooted de novo at its midpoint and then rotated to untangle: (a) genome vs Skp, (b) genome vs SurA, (c) Skp vs SurA. Under each tanglegram printed the pair's congruence as the patristic-distance (Mantel) and per-branch (Fitch) Spearman correlations (the partial Mantel correlation of Skp and SurA with the genome distance matrix held fixed (with its permutation p-value) is shown as an additional metric under the Skp vs SurA tree). (d) Per-branch SurA vs Skp amino-acid substitutions inferred on every branch of the genome tree by Fitch parsimony, annotated with the Spearman correlation and the rate-controlled partial correlation (co-divergence with the genome rate removed)." %}

But instead of putting this in the manuscript as another Supplementary Figure, we polished it in Inkscape to turn it into a main figure so we can explicitly show the trees in the context of the within-SynGC AAI divergence across all genes to better appreciate the congruence, which ended up looking like this:

{% include IMAGE path="images/Figure_6.png" width="80" caption="Comparison of Skp vs SurA vs genome trees. Pairwise tanglegrams display three different comparisons: from left-to-right, (1) the genome tree versus the Skp tree, (2) the Skp tree versus the SurA tree, and (3) SurA tree versus the genome tree. Under each tanglegram, the congruence between the two trees are shown as the patristic-distance (Mantel) and per-branch (Fitch) Spearman correlations. The figure also includes the pangenome subgraphs for the region that encodes Skp and the one that encodes SurA along with within-SynGC average amino acid sequence identity of all genes. The superimposed protein structures show the congruence between AlphaFold2-predicted protein structures for all Skp sequences and all SurA sequences (Figure 6 in our manuscript)." %}

Going back to the reason why we did this analysis at the first place, now we can confidently say the answer appears to be a resounding yes in deed: under the pairwise distance (Mantel) test the Skp and SurA gene trees are about as congruent with each other (Spearman r = 0.74) as the genome tree is with itself across two metrics, and about 1.6 to 1.8 times as congruent as either gene is with the genome (Skp-genome r = 0.42, SurA-genome r = 0.45). The per-branch substitution test tells the same story (Skp-SurA r = 0.98 vs 0.90 and 0.92 against the genome). Crucially, the excess survives removing the genome: Skp and SurA remain strongly congruent after the genome distance matrix is partialled out (partial Mantel r = 0.66, p < 1e-4), and their per-branch substitutions still co-vary once genome-wide branch length is controlled for (partial r = 0.87). In other words, two divergence valleys with no physical connection in the genome share a genealogy that the genome phylogeny alone does not explain, exactly as expected if a single co-selective regime on the periplasmic chaperone / outer-membrane-protein biogenesis pathway shapes both.

Since we really were pushing the boundaries of space in our manuscript, we included a very short summary of this very big finding towards the end of that section.

---

But here is one fun note for the curious: The polished figure above includes a distance between the regions that encode Skp and SurA in the pangenome graph. Which is not quite easy to estimate since individual genomes can have different number of genes in between. We came up with that number using this very useful anvi'o program, {% include PROGRAM name="anvi-export-pan-subgraph" %}, which can export a FASTA file for each genome that contributes to a given subgraph between two SynGCs in the larger graph. So, we first used the first SynGC that was downstream to Skp, and the first SynGC that was upstream to SurA, to export the FASTA files from each genome that represented the target region:

```bash
# activate the anvio-dev environment
conda deactivate
conda activate anvio-dev

anvi-export-pan-subgraph -p 01_DATA/Undatipelagibacter/06_PANGRAPH/Undatipelagibacter-PAN-GRAPH.db \
                         -e 01_DATA/Undatipelagibacter/external-genomes.txt \
                         --graph-nodes GC_00000724_1,GC_00000909_1 \
                         -o 01_DATA/Undatipelagibacter/FROM_SUR_A_TO_SKP_REGIONS
```

which produced the following terminal output::

```no-copy
WARNING
===============================================
The pan database is being initialized without a genomes storage.

Pan Graph DB ................................................: Initialized: 01_DATA/Undatipelagibacter/06_PANGRAPH/Undatipelagibacter-PAN-GRAPH.db (v. 21)
Pangenome graph database .....................: Undatipelagibacter
Pan graph database ...........................: 01_DATA/Undatipelagibacter/06_PANGRAPH/Undatipelagibacter-PAN-GRAPH.db
Nodes to export ..............................: GC_00000724_1, GC_00000909_1
Gene caller ids ..............................: Kept as they are to match the source contigs databases
Loci .........................................: 
    - 756 to 987 (231 genes) for HIMB122
    - 757 to 994 (237 genes) for HIMB140
    - 785 to 1045 (260 genes) for HIMB1488
    - 776 to 999 (223 genes) for HIMB1491
    - 727 to 948 (221 genes) for HIMB1493
    - 801 to 1072 (271 genes) for HIMB1506
    - 750 to 996 (246 genes) for HIMB1507
    - 757 to 986 (229 genes) for HIMB1513
    - 728 to 949 (221 genes) for HIMB1518
    - 741 to 969 (228 genes) for HIMB1526
    - 741 to 969 (228 genes) for HIMB1552
    - 774 to 1001 (227 genes) for HIMB1556
    - 820 to 1061 (241 genes) for HIMB1559
    - 797 to 1032 (235 genes) for HIMB1573
    - 732 to 988 (256 genes) for HIMB1577
    - 741 to 968 (227 genes) for HIMB1593
    - 809 to 1050 (241 genes) for HIMB1597
    - 782 to 1020 (238 genes) for HIMB1611
    - 733 to 989 (256 genes) for HIMB1631
    - 730 to 958 (228 genes) for HIMB1636
    - 738 to 966 (228 genes) for HIMB1641
    - 720 to 959 (239 genes) for HIMB1662
    - 756 to 989 (233 genes) for HIMB1685
    - 758 to 1029 (271 genes) for HIMB1701
    - 750 to 976 (226 genes) for HIMB1702
    - 764 to 1012 (248 genes) for HIMB1723
    - 779 to 1017 (238 genes) for HIMB1758
    - 725 to 957 (232 genes) for HIMB1765
    - 740 to 961 (221 genes) for HIMB1770

✓ export_pan_subgraph.py took 0:07:52.148705
```

Then ran the following commandline to sort the exported FASTA files by length to get a sense of the shortest ditsance between the two genes:

```bash
for i in 01_DATA/Undatipelagibacter/FROM_SUR_A_TO_SKP_REGIONS/*fa; do length=$(grep -v '>' $i | wc -c); echo $length; done | sort -n
```

Which produced the following output:

```no-copy
195369
195369
195369
203821
206518
206542
208325
208515
208665
208665
208665
208665
210616
213142
213317
214262
215052
216872
219457
219457
221560
222238
222238
224251
229419
232595
232595
245448
247036
```

That's why in the figure we reported the distance between Skp- and SurA-coding regions to be over 195 kbp (even though it can be up to closer to 250 kbp in some genomes).


## How diverse is Skp in the environment?

This part is not in our manuscript, but it is a natural question to ask after all the analyses we have done so far. Is the divergence profile we observe is a by-product of working with a small set of isolates, or is it representative of what is out there in the environment?

Of course, it is notoriously difficult to address this quesion given very well-understood limitations of metagenomic assembly. The scenario around Skp is a nightmare for an assembler: conserved flanks with a highly divergent gene in the middle. This will undoubtedly lead to misassemblies, and only a fraction of Skp genes will be recovered from a metagenome with their flanking region in long-enough contigs.

Here we took advantage of four long-read metagenomic assemblies our group has generated from surface ocean samples from Hawai'i and the northwestern Sargasso Sea, and implemented an extremely stringent analysis of everything we could fish out of these assemblies.

Two of the first two long-read metagenomes come from the **Hawaiʻi Diel Sampling (HaDS)** project we described [here](https://merenlab.org/data/hads/). We are still working on this dataset, but we made the datasets publicly available and you can download the two station-specific long-read (LR) co-assemblies as anvi'o {% include ARTIFACT name="contigs-db" text="contigs-dbs" %} files from [here](https://doi.org/10.6084/m9.figshare.28784717). The other two are from the **Bermuda Atlantic Time-series Study (BATS)** site. One of them is sampled in March and the other in September, both from 15 m depth. These are MUCH deeply sequenced long-read co-assemblies, and unfortunately they are not publicly available at the time of writing. But we will add a permanent link to them here as soon as they are released, so that this section can be reproduced end to end.

We described all four in a two-column file, `LR-COASSEMBLIES.txt`, using the same format as {% include ARTIFACT name="external-genomes" %}:

|**name**|**contigs_db_path**|
|:--|:--|
|HIMB_STO1|01_DATA/STO1-LR-COASSEMBLY-CONTIGS.db|
|HIMB_xHP1|01_DATA/xHP1-LR-COASSEMBLY-CONTIGS.db|
|BATS_SEPT|01_DATA/BATS_SEP_015m_61_10.db|
|BATS_MARC|01_DATA/BATS_MAR_015m_52_09.db|

Since only the two HaDS co-assemblies are public, the reproducible workflow downloads these two (about 2 GB each, and about 7 GB each once decompressed) and lists them in `02_RESULTS/LR-COASSEMBLIES.txt`, so that you can reproduce everything that follows for them:

```bash
# activate the anvio-dev environment
conda deactivate
conda activate anvio-dev

mkdir -p 02_RESULTS/HADS-COASSEMBLY

curl -L https://api.figshare.com/v2/file/download/53626511 \
     -o 02_RESULTS/HADS-COASSEMBLY/xHP1-LR-COASSEMBLY-CONTIGS.db.gz
gzip -d -f 02_RESULTS/HADS-COASSEMBLY/xHP1-LR-COASSEMBLY-CONTIGS.db.gz

curl -L https://api.figshare.com/v2/file/download/53626514 \
     -o 02_RESULTS/HADS-COASSEMBLY/STO1-LR-COASSEMBLY-CONTIGS.db.gz
gzip -d -f 02_RESULTS/HADS-COASSEMBLY/STO1-LR-COASSEMBLY-CONTIGS.db.gz

anvi-script-gen-genomes-file --input-dir 02_RESULTS/HADS-COASSEMBLY \
                             --output-file 02_RESULTS/LR-COASSEMBLIES.txt
```

Together the four co-assemblies bring together a massive search space dominated by the BATS assemblies:

|**assembly**|**contigs**|**assembly size**|**coding gene calls**|**COG release**|
|:--|--:|--:|--:|:--|
|HIMB_STO1|170,280|3.92 Gbp|4,463,064|COG20|
|HIMB_xHP1|171,698|3.91 Gbp|4,016,669|COG20|
|BATS_SEPT|467,030|13.24 Gbp|14,611,120|COG24|
|BATS_MARC|359,745|12.14 Gbp|13,330,967|COG24|
|**total**|**1,168,753**|**33.21 Gbp**|**36,421,820**||

Note the last column. The two projects were annotated at different times and therefore carry **different COG releases**. But it matters not, as we didn't search for Skp annotations to pull out loci that we may be interested given that an annotation-driven search was going to be biased towards the conserved end of the distribution we are trying to measure.

So we inverted the problem: instead of searching for the Skp gene, we searched for **the neighborhood Skp lives in**, and then took whatever gene sat in the Skp slot regardless of whether anything had annotated it. The locus layout we anchored on is the one from `02_RESULTS/Undatipelagibacter/SKP_LOCUS_MAP.txt`, in genomic coordinate order:

|**LpxI**|**LpxA**|**LpxD**|**FabA**|**[Skp]**|**BamA**|**Dxr**|**CdsA**|**UppS**|
|:--|:--|:--|:--|:--|:--|:--|:--|:--|
|COG3494|COG1043|COG1044|COG0764|**?**|COG4775|COG0743|COG0575|COG0020|

Every flanking position is a conserved, confidently annotated gene. Only the middle one is a mystery, hopefully, Skp. But we went one step ahead to make sure those mysterious genes that sit in this neighborhood had nothing to do with Skp. We built an HMM from the 29 reference Skp proteins we know about (using the very `muscle` alignment from the [phylogenetics section](#recovery-and-phylogenetics-of-skp-genes) above), and discareded those that did not match. This way both **synteny** and **sequence** had to agree before we accepted a locus for downsteram analyses.

{:.notice}
As a sanity check, running the same search strategy against the 29 isolate {% include ARTIFACT name="contigs-db" text="contigs-dbs" %} did recover **29 of 29** Skp genes, one per genome, with no false positives, and the gene caller ids it reports match the Skp gene clusters in the pangenome exactly. As expected, the HMM also recovered all 29 reference proteins.

The HMM insurance may appear as a gatekeeper for diverse Skp sequences, but the 29 reference proteins we used to build it share only about 40% amino acid identity among themselves on average (and as little as 25% between the most distant pairs), so `hmmbuild` derives a deliberately broad, high-entropy profile that encodes the variability of Skp. Indeed, when we searched against 36.4 million gene calls in our dataset, the Skp genes we ended up accepting scored at a **median E-value of 6e-38**. The very weakest of them at 2e-18, even though the median is only 39% identical to the nearest cultured Skp. We interpret this as "HMM is doing its job, and it is not the limiting factor in this search".

Of the **1,431** loci in long-read assmblies that satisfied our stringent synteny criteria, **1,424** also cleared the HMM. All these steps are neatly encapculated in a Python script, [skp_environmental_survey.py](https://github.com/merenlab/Henoch_et_al_2026_pangenome_graphs/blob/main/00_SCRIPTS/skp_environmental_survey.py),  which makes use of the anvio' API and it exports each surviving locus as an individual {% include ARTIFACT name="contigs-db" %} from the long-read assemblies (an immense power that is brough to you by, anvi'o).

This script can take any number of assemblies, so the same command works whether you have two co-assemblies or twenty as long as your assemblies are listed in `02_RESULTS/LR-COASSEMBLIES.txt`:

```bash
python3 00_SCRIPTS/skp_environmental_survey.py \
        -e 02_RESULTS/LR-COASSEMBLIES.txt \
        --reference-skp-alignment 02_RESULTS/Undatipelagibacter/SKP-PHYLOGENETICS/UNDATIPELAGIBACTER_SKP_GENES_AA_RAW.fa \
        -o 02_RESULTS/Undatipelagibacter/SKP-ENVIRONMENTAL-LOCI \
        -T 12
```

Here are some additional details about how the script works and what it outputs:

* **Every locus is written in the same orientation**. A contig may carry the locus either way around, so the script scores the flanking gene order in both readings and reverse-complements the sequence when the reversed reading wins. Of the loci we recovered, **688 of 1,424** had to be flipped (almost half, which is reassuring). We made sure that the orientation is decided by gene synteny rather than by the strand of any single gene since we didn't know whether the orientation of Skp or any other gene could indicate the locus direction.
* **Every locus starts and ends with the same gene**. Each exported locus is trimmed to run from LpxA (COG1043) to Dxr (COG0743). Both are single-COG backbone genes present in essentially every locus, which gives the pangenome graph one entry node and one exit node.
* **COG annotations are given a release-neutral copy**. {% include PROGRAM name="anvi-gen-genomes-storage" %} keeps only the annotation sources it finds common to every genome, so pooling COG20-annotated and COG24-annotated loci silently discards whichever release is in the minority (which would have left 1,311 of the 1,424 loci with no functional annotation at all in our case). So the script sneaks into the contigs-db an additional copy of every COG entry under `COG_FUNCTION` (and `COG_CATEGORY`, `COG_PATHWAY`) so the pooled pangenome is still functionally annotated.
* The script names each locus as `<assembly_name>_<gene_callers_id>`, where the gene caller id is that of the Skp gene in the *original* co-assembly, so every exported locus can be traced back to exactly where it came from.

Here is the most informative part of the output of the script:

```no-copy
ALL ASSEMBLIES: FROM Skp-LIKE PROTEINS TO ACCEPTED LOCI
=======================================================
Skp-like proteins (HMM, E < 1e-05) ...........: 7,756
  ...Bracketed by FabA and BamA ..............: 2,654 (-5,102)
  ...Flank concordance >= 6/8 ................: 1,935 (-719)
  ...Skp gene >= 140 aa ......................: 1,848 (-87)
  ...Both boundary anchors present (LpxA, Dxr) : 1,808 (-40)
  ...No split gene calls .....................: 1,424 (-384)

ACCEPTED LOCI ................................: 1,424
```

The last one (no split gene calls) costs us a great deal of loci :/ But given that the long-read assemblies carry a lot of indel errors, and an indel inside a gene risks a lot of what we are interested downstream, we couldn't afford to have any split gene calls, so we stayed on the safe side. Th same goes for the `--min-skp-length 140`, which drops any locus that encodes a Skp that is much shorter than the expected lenght of ~170 amino acids. Together these two filters removed **471** candidates, but it was most probably worth it, even though they were almost CERTAINLY real Skp loci as they have the right synteny, and they have a Skp gene the HMM recognizes, but we cut our losses and move on:

```no-copy
WHAT THE STRINGENCY COST
===============================================
471 candidates had the right synteny and a real Skp gene, and were dropped only
because their Skp gene call was truncated or a neighbouring gene was split by an
assembly indel. Those are very probably genuine Skp loci. Whatever number of
loci this run accepts is therefore a floor on the Skp diversity out there, not
an estimate of it.
```

At the end, we kept 89 loci from `HIMB_STO1`, 24 from `HIMB_xHP1`, 534 from `BATS_SEPT` and 777 from `BATS_MARC`, where each one of these loci are as reliable as possible with a median Skp gene lenght of 170 (which ranges between 166 and 172 in the isolates).

If you run the survey with the two public HaDS co-assemblies only, as our reproducible workflow does, you get exactly these 89 and 24 loci. `anvi-script-gen-genomes-file` names the two co-assemblies `STO1-LR-COASSEMBLY` and `xHP1-LR-COASSEMBLY` (rather than `HIMB_STO1` and `HIMB_xHP1`), and the summary of the output looks like this:

```no-copy
ALL ASSEMBLIES: FROM Skp-LIKE PROTEINS TO ACCEPTED LOCI
===============================================
Skp-like proteins (HMM, E < 1e-05) ...........: 1,119
  ...Bracketed by FabA and BamA ..............: 418 (-701)
  ...Flank concordance >= 6/8 ................: 202 (-216)
  ...Skp gene >= 140 aa ......................: 187 (-15)
  ...Both boundary anchors present (LpxA, Dxr) : 184 (-3)
  ...No split gene calls .....................: 113 (-71)

ACCEPTED LOCI ................................: 113
```

Here, 86 likely Skp loci are lost to the assembly-quality filters, 58 of the 113 loci had to be reverse-complemented, and their Skp genes are 144 to 176 amino acids long (median 170). The commands below then build a {% include ARTIFACT name="genomes-storage-db" %} of 113 loci with 679 gene calls (9 of them partial), a pangenome of 29 gene clusters, and a pangenome graph of 30 nodes and 51 edges in a single component.

The 1,424 loci are _close to non-redundant_. **1,209** of them are unique amino acid sequences. Clustered by amino acid identity, and set against the 29 Skp genes from culture:

|**amino acid identity**|**environmental Skp variants**|**isolate Skp variants**|**ratio**|
|:--|--:|--:|--:|
|100% (identical)|1,209|19|63.6x|
|>= 95%|916|19|48.2x|
|>= 90%|777|19|40.9x|
|>= 80%|518|18|28.8x|
|>= 70%|350|18|19.4x|

So four long-read metagenomes, filtered as harshly as we knew how, yielded somewhere between **19 and 64 times** as many distinct Skp variants as our 29 isolates did depending on where you draw the clustering threshold. At the most conservative threshold in that table, 350 distinct Skp variants against 18. The more striking number is how far these sequences sit from the cultured ones. The 1,424 environmental Skp proteins are between **31.5% and 83.4%** identical to the closest of the 29 isolate Skp genes, with a median of **38.9%**. Remember, the mean pairwise amino acid identity *among* the 29 isolate Skp genes was **39.7%**. In other words, a typical environmental Skp at this locus is about as distant from the cultured Skp genes as the cultured Skp genes are from one another.

We moved on to see some of these results in action. We generated a {% include ARTIFACT name="genomes-storage-db" %} from the 1,424 loci, which is the first step in building a pangenome:

```bash
anvi-gen-genomes-storage -e 02_RESULTS/Undatipelagibacter/SKP-ENVIRONMENTAL-LOCI/SKP-ENV-LOCI.txt \
                         -o 02_RESULTS/Undatipelagibacter/SKP-ENVIRONMENTAL-LOCI/SKP-ENV-LOCI-GENOMES.db \
                         --force-overwrite
```

```no-copy
Number of genomes ............................: 1,424 (internal: 0, external: 1,424)
Number of gene calls .........................: 8,557
Number of partial gene calls .................: 56
Number of non-coding gene calls ..............: 0
```

Then we built the pangenome itself. Anvi'o complained that 1,424 genomes is far more than its pangenomics workflow is designed for. And since in our case each 'genome' is a six-gene locus rather than an actual genome, we told anvi'o to proceed anyway:

```bash
anvi-pan-genome -g 02_RESULTS/Undatipelagibacter/SKP-ENVIRONMENTAL-LOCI/SKP-ENV-LOCI-GENOMES.db \
                -n SKP-ENV-LOCI \
                -T 12 \
                --force-overwrite \
                --I-know-this-is-not-a-good-idea
```

The pangneome found 132 gene clusters across six synteny positions. We continued to build a pangenome graph:

```bash
anvi-pan-genome-graph -p 02_RESULTS/Undatipelagibacter/SKP-ENVIRONMENTAL-LOCI/SKP-ENV-LOCI-PAN.db \
                      -g 02_RESULTS/Undatipelagibacter/SKP-ENVIRONMENTAL-LOCI/SKP-ENV-LOCI-GENOMES.db \
                      -e 02_RESULTS/Undatipelagibacter/SKP-ENVIRONMENTAL-LOCI/SKP-ENV-LOCI.txt \
                      -o 02_RESULTS/Undatipelagibacter/SKP-ENVIRONMENTAL-LOCI/SKP-ENV-LOCI-PAN-GRAPH.db \
                      --force-overwrite \
                      --min-line-pair-hits 3
```

```no-copy
Candidate edges from gene clusters ..........................: 4,486,394
Lines retained ..............................................: 1,424
Orientation components ......................................: 1 (largest covers 1,424/1,424 lines)
Odd-cycle contradictions detected ...........................: 0 (globally consistent)
Graph nodes .................................................: 136
Graph edges .................................................: 262
Lines fused via pangenome graph engine ......................: 1,424 / 1,424
Lines added as orphan chains ................................: 0
Components ..................................................: 1 (largest = 136 nodes)
```

All 1,424 loci fused into a **single component** of 136 nodes with no orphans and no orientation contradictions, and the 132 gene clusters resolve into only 136 synteny gene clusters, essentially one node per gene cluster out of 4.5 million candidate edges :)

{:.warning}
`--min-line-pair-hits 3` is a critical and needed flag since the defaults implemented in {% include PROGRAM name="anvi-pan-genome-graph" %} considers bacterial chromosomes, and not short loci extracted from who knows where. This parameter sets the minimum number of shared edges between two contigs before the pair is given a relative orientation, and it defaults to **50**, which would have put all of them in a separate component (and which it indeed did, so we remembered the flag for a second run before writing these lines here).

Once the pangenome graph was ready, we visualized it:

```bash
anvi-display-pan-graph -p 02_RESULTS/Undatipelagibacter/SKP-ENVIRONMENTAL-LOCI/SKP-ENV-LOCI-PAN-GRAPH.db \
                       -g 02_RESULTS/Undatipelagibacter/SKP-ENVIRONMENTAL-LOCI/SKP-ENV-LOCI-GENOMES.db
```

Displaying that first graph turned out to be the a useful quality check as it revealed a small number of loci that ran odd connections through the upstream half of the backbone. We inspected these oddities by hand, and removed the lines matcing to the following eleven from `02_RESULTS/Undatipelagibacter/SKP-ENVIRONMENTAL-LOCI/SKP-ENV-LOCI.txt`:

```no-copy
BATS_SEPT_4867286     BATS_SEPT_10197987    BATS_MARC_10652962
BATS_SEPT_13643101    BATS_SEPT_11151987    BATS_MARC_12955142
BATS_SEPT_10452227    BATS_SEPT_2852192     BATS_MARC_2199368
BATS_SEPT_5891458     HIMB_xHP1_768388
```

In the HaDS-only run, the last one is the locus `xHP1_LR_COASSEMBLY_768388` (the only locus with seven genes rather than six). Our `run.sh` stops at the first graph, before this manual curation.

And then recalculated re-generated the genomes storage, pangenome, and pangenome graph using the same commands above, and visualized the final graph again (with [these settings](images/skp_environmental_pangenome_graph_settings.png) in case you are really interested in reproducing the exact same figure):

```bash
anvi-display-pan-graph -p 02_RESULTS/Undatipelagibacter/SKP-ENVIRONMENTAL-LOCI/SKP-ENV-LOCI-PAN-GRAPH.db \
                       -g 02_RESULTS/Undatipelagibacter/SKP-ENVIRONMENTAL-LOCI/SKP-ENV-LOCI-GENOMES.db
```
{% include IMAGE path="images/skp_environmental_pangenome_graph.png" width="80" caption="The final pangenome graph, built from the 1,413 environmental Skp loci that survived manual inspection. With the eleven artefact-carrying loci removed, the LpxA-to-Dxr backbone runs clean and every parallel path through the graph is a genuine Skp variant." %}

Something fascinating, but not surprising, at all.

## Comparing variable regions with PPanGGOLiN

[PPanGGOLiN](https://github.com/labgem/PPanGGOLiN) ([Gautreau et al. 2020](https://doi.org/10.1371/journal.pcbi.1007732)) also turns a pangenome into a graph of gene families and their neighborhoods. It sorts the gene families into a persistent, a shell, and a cloud partition, and its method panRGP ([Bazin et al. 2020](https://doi.org/10.1093/bioinformatics/btaa792)) uses this graph to predict *regions of genomic plasticity* (RGPs) in every genome. RGPs that sit between the same persistent genes in different genomes form a *spot*. To find RGPs, panRGP scores stretches of genes: every non-persistent gene adds one point, and every persistent gene subtracts three. With the default settings, a stretch becomes an RGP if it scores at least four points and is at least 3,000 bp long.

To compare the RGPs with our variable regions (VRs), we gave PPanGGOLiN exactly the input of the *Undatipelagibacter* pangenome graph: the 29 reoriented genomes, their anvi'o gene calls, and the anvi'o gene clusters. This way, the two approaches differ only in how they find variable regions, and every gene can be compared one to one. The script [ppanggolin_export_inputs.py](https://github.com/merenlab/Henoch_et_al_2026_pangenome_graphs/blob/main/00_SCRIPTS/ppanggolin_export_inputs.py) writes this input from the contigs databases and the pan-db, which it reads directly, without anvi'o. Its outputs are:

* a GFF3 file per genome with every coding gene call and the genome sequence,
* the list of these files for `ppanggolin --anno`,
* the gene clusters for `ppanggolin --clusters`, and
* a table that links PPanGGOLiN's gene IDs to the anvi'o gene calls.

Since our genomes are complete, circular chromosomes, `--circular` marks their contigs as circular:

```bash
# activate the ppanggolin environment
conda deactivate
conda activate ppanggolin

mkdir -p 02_RESULTS/Undatipelagibacter/PPANGGOLIN

python3 00_SCRIPTS/ppanggolin_export_inputs.py \
        -e 01_DATA/Undatipelagibacter/external-genomes.txt \
        -p 01_DATA/Undatipelagibacter/03_PAN/Undatipelagibacter-PAN.db \
        -d 02_RESULTS/Undatipelagibacter/PPANGGOLIN/INPUT \
        --circular
```

```no-copy
Exported 43990 coding gene calls of 29 genomes to /[some path to]/02_RESULTS/Undatipelagibacter/PPANGGOLIN/INPUT (circular contigs): 43961 in 3604 gene clusters of the pangenome, 29 in none (one family each).
```

The 29 gene calls in no gene cluster are one per genome, and the pangenome graph keeps them as `GC_UNKNOWN`. To keep the gene order identical to the graph, each of them becomes a gene family of its own.

Next, `ppanggolin all` runs every step of PPanGGOLiN on our gene clusters: the partitions, RGPs, spots and modules. Then `ppanggolin write_genomes --table` writes one table per genome that lists the family, partition, RGP and spot of every gene. `HDF5_USE_FILE_LOCKING=FALSE` turns off the file locking of the HDF5 library, which some file systems do not support. It does not change the results:

```bash
ppanggolin --version > 02_RESULTS/Undatipelagibacter/PPANGGOLIN/ppanggolin_version.txt

HDF5_USE_FILE_LOCKING=FALSE ppanggolin all \
        --anno 02_RESULTS/Undatipelagibacter/PPANGGOLIN/INPUT/genomes_anno.list \
        --clusters 02_RESULTS/Undatipelagibacter/PPANGGOLIN/INPUT/gene_clusters.tsv \
        -o 02_RESULTS/Undatipelagibacter/PPANGGOLIN/OUTPUT \
        -c 12 \
        -f

HDF5_USE_FILE_LOCKING=FALSE ppanggolin write_genomes \
        -p 02_RESULTS/Undatipelagibacter/PPANGGOLIN/OUTPUT/pangenome.h5 \
        --table \
        -o 02_RESULTS/Undatipelagibacter/PPANGGOLIN/GENOME_TABLES \
        -f
```

At the end of its output, `ppanggolin all` summarizes the pangenome:

```no-copy
Content:
    Genes: 43990
    Genomes: 29
    Families: 3633
    Edges: 4466
    Persistent:
        Family_count: 1298
        min_genomes_frequency: 0.83
        max_genomes_frequency: 1.0
        sd_genomes_frequency: 0.02
        mean_genomes_frequency: 0.99
    Shell:
        Family_count: 166
        min_genomes_frequency: 0.28
        max_genomes_frequency: 0.83
        sd_genomes_frequency: 0.18
        mean_genomes_frequency: 0.5
    Cloud:
        Family_count: 2169
        min_genomes_frequency: 0.03
        max_genomes_frequency: 0.28
        sd_genomes_frequency: 0.05
        mean_genomes_frequency: 0.06
    Number_of_partitions: 3
    RGP: 340
    Spots: 51
```

Finally, the script [ppanggolin_comparison.py](https://github.com/merenlab/Henoch_et_al_2026_pangenome_graphs/blob/main/00_SCRIPTS/ppanggolin_comparison.py) matches every gene call of the pangenome graph with its PPanGGOLiN gene. A gene counts as variable in the graph if it lies in a VR, and in PPanGGOLiN if it lies in an RGP. The script compares the two at the level of genes and regions. For every locus given with `--locus`, it also reports whether PPanGGOLiN finds it. We used the three loci of this study: the PVR (region 32), Skp (region 152), and SurA (region 232):

```bash
# activate the henoch_et_al_2026 environment
conda deactivate
conda activate henoch_et_al_2026

python3 00_SCRIPTS/ppanggolin_comparison.py \
        -g 02_RESULTS/GENESxSYNGCs_combined.txt \
        -s 02_RESULTS/SYNGCs_combined.txt \
        --species Undatipelagibacter \
        -m 02_RESULTS/Undatipelagibacter/PPANGGOLIN/INPUT/gene_map.tsv \
        -t 02_RESULTS/Undatipelagibacter/PPANGGOLIN/GENOME_TABLES/table \
        -d 02_RESULTS/Undatipelagibacter/PPANGGOLIN/COMPARISON \
        --locus PVR=32 \
        --locus Skp=152 \
        --locus SurA=232
```

```no-copy
Removed 886 gene calls in 42 'rna' SynGCs.
Genes: 43990, in VRs 8755, in RGPs 4878, in both 4755
  Jaccard 0.536 (per genome 0.422-0.681); 54.3% of the VR genes are in RGPs, 97.5% of the RGP genes in VRs
  vr_only: cloud 704, persistent 2356, shell 940
  rgp_only: cloud 2, persistent 121
  vr_only by run: persistent 2356, run_below_3000_bp 28, run_below_4_genes 1616
  vr_only persistent: 2356 genes; 2230 in 85 accessory gene clusters absent from 1-5 of 29 genomes (SynGCs: accessory 2175, rearrangement 55), 126 in core gene clusters (SynGCs: rearrangement 99, duplication 27)
VRs: 172, with any gene in an RGP 65, with >= 50% of their genes in RGPs 46
RGPs: 340, with >= 50% of their genes in VRs 340, touching more than one VR 77, touching none 0
PVR (region 32): 1590 genes in 29 genomes, 1590 in RGPs (29 genomes, 29 RGPs, spots spot_3:29), partitions cloud:1508,shell:81,persistent:1
Skp (region 152): 29 genes in 29 genomes, 0 in RGPs (0 genomes, 0 RGPs, spots -), partitions cloud:29
SurA (region 232): 59 genes in 29 genomes, 0 in RGPs (0 genomes, 0 RGPs, spots -), partitions shell:33,cloud:26
Tables written to 02_RESULTS/Undatipelagibacter/PPANGGOLIN/COMPARISON
```

At the level of genes, the two sets overlap with a Jaccard index of 0.54. Nearly every RGP gene is also in a VR (97.5%, 4,755 of 4,878), but only about half of the VR genes are in an RGP (54%, 4,755 of 8,755). Almost all of this difference comes from two rules of RGP detection:

* **RGPs are built from non-persistent genes.** PPanGGOLiN calls 2,356 VR genes persistent. Of these, 2,230 belong to 85 accessory gene clusters that are absent from one to five genomes, which PPanGGOLiN still counts as persistent (its persistent families occur in 83% to 100% of the genomes). The other 126 are core genes that the pangenome graph places in VRs because they are rearranged (99) or duplicated (27). PPanGGOLiN keeps one node per gene family and counts them as persistent like every other core gene.
* **RGPs need at least four consecutive non-persistent genes** to reach a score of four. 1,616 VR genes lie in shorter stretches, and 28 more lie in stretches shorter than 3,000 bp.

As a result, 107 of the 172 VRs contain no RGP gene at all, and 46 have at least half of their genes in RGPs. Every one of the 340 RGPs has at least half of its genes in VRs. 77 RGPs span more than one VR. 70 of them do so by including a few backbone genes between two VRs, since an RGP tolerates persistent genes at a cost of three points each. These RGPs also hold 84 of the 121 persistent RGP genes outside VRs.

For the three loci of this study, PPanGGOLiN finds the following:

|**locus**|**graph region**|**gene calls**|**gene calls in RGPs**|**PPanGGOLiN partitions of the gene calls**|
|:--|--:|--:|--:|:--|
|PVR|32|1,590|1,590|cloud 1,508, shell 81, persistent 1|
|Skp|152|29|0|cloud 29|
|SurA|232|59|0|shell 33, cloud 26|

PPanGGOLiN finds the PVR completely, as one RGP per genome, and these 29 RGPs form a single spot. PPanGGOLiN numbers its spots anew in every run, so this spot may have another number in your run; all other numbers stay the same. PPanGGOLiN does not find Skp or SurA in any genome:

* **Skp** is a single gene per genome. Since the Skp sequences fall into 12 gene clusters, each cluster occurs in only one to seven genomes and belongs to the cloud. A single gene can not reach the minimum score of an RGP.
* **SurA** lies in stretches of only two to three non-persistent genes, which are also below the minimum.

In other words, the small variable loci at the center of this study are too small for RGPs by design, while the pangenome graph resolves each of them as a VR of its own.

The folder `02_RESULTS/Undatipelagibacter/PPANGGOLIN/COMPARISON` holds the tables behind these numbers:

* `PPANGGOLIN_GENES.txt`: one row per gene;
* `PPANGGOLIN_GENE_OVERLAP.txt`: the overlap per genome;
* `PPANGGOLIN_DISCORDANT_GENES.txt`: the genes that only one method finds, by category;
* `PPANGGOLIN_VARIABLE_REGIONS.txt` and `PPANGGOLIN_RGPS.txt`: one row per VR and per RGP;
* `PPANGGOLIN_KNOWN_LOCI.txt` and `PPANGGOLIN_KNOWN_LOCI_GENOMES.txt`: the loci, and the loci per genome.

## Closing notes

At the end of the workflow, your work directory looks like this:

```
.
├── 00_SCRIPTS
├── 01_DATA
│   ├── Atlantikopelagibacter         (the same layout as Undatipelagibacter,
│   ├── Coralipelagibacter             without FROM_SUR_A_TO_SKP_REGIONS)
│   ├── Fontibacterium
│   ├── Pelagibacter
│   ├── Undatipelagibacter
│   │   ├── 00_LOGS
│   │   ├── 01_FASTA
│   │   ├── 02_CONTIGS
│   │   ├── 03_PAN
│   │   ├── 04_DIAMOND
│   │   ├── 05_ANI
│   │   ├── 06_PANGRAPH
│   │   ├── 07_SUMMARY
│   │   ├── FROM_SUR_A_TO_SKP_REGIONS
│   │   ├── external-genomes.txt
│   │   ├── fasta-all.txt
│   │   ├── fasta-selected.txt
│   │   ├── fasta.txt
│   │   ├── fna
│   │   ├── identical-genomes.txt
│   │   └── selected-genomes.txt
│   └── Xanthinipelagibacter
├── 02_RESULTS
│   ├── GENESxSYNGCs_combined.txt
│   ├── HADS-COASSEMBLY
│   ├── LR-COASSEMBLIES.txt
│   ├── PVR
│   ├── REGIONS_combined.txt
│   ├── SYNGCs_combined.txt
│   └── Undatipelagibacter
│       ├── ALPHAPROTEOBACTERIAL_SCGs
│       ├── PAN-SUMMARY
│       ├── PPANGGOLIN
│       ├── SIMILARITY-PER-POSITION
│       ├── SKP-ENVIRONMENTAL-LOCI
│       ├── SKP-EXTENDED-LOCI
│       ├── SKP-PHYLOGENETICS
│       ├── SKP_COIMPORT_CFML
│       ├── SKP_COIMPORT_TRACTS.txt
│       ├── SKP_GENOMEWIDE_CODIVERGENCE_NULL.txt
│       ├── SKP_LOCUS_ALIGNED.fa
│       ├── SKP_LOCUS_MAP.txt
│       ├── SURA-PHYLOGENETICS
│       ├── UNDATIPELAGIBACTER-PHYLOGENOMICS
│       ├── UNDATIPELAGIBACTER_SKP_GENES_AA_UNALIGNED.fa
│       ├── UNDATIPELAGIBACTER_SURA_GENES_AA_UNALIGNED.fa
│       ├── conversion_summary.txt
│       ├── conversion_summary_sankey.{png,svg}
│       ├── cvs_continuity.{png,svg}
│       ├── functional_distribution_by_artifact.{png,svg}
│       ├── functional_distribution_clustering.{png,svg}
│       ├── functional_distribution_hellinger.txt
│       ├── functional_distribution_hellinger_per_genome.txt
│       ├── functional_distribution_null.txt
│       ├── functional_distribution_stack.txt
│       ├── gene_clusters_summary.txt
│       ├── metrics_clustering.{png,svg}
│       ├── metrics_clustering_cvs.{png,svg}
│       ├── regions_summary.txt
│       ├── sequence_similarity_per_region.txt
│       ├── similarity_per_position.{png,svg}
│       ├── skp_genome_phylogenetic_congruence.{png,svg}
│       ├── skp_operon_coimport_control.{png,svg}
│       ├── skp_operon_coselection.{png,svg}
│       ├── skp_operon_recombination.{png,svg}
│       ├── skp_operon_recombination_breakpoints.{png,svg}
│       ├── skp_sura_genome_tree_congruence.{png,svg}
│       └── synteny_gene_clusters_summary.txt
├── README.md
└── run.sh
```

If you ran into something that did not behave as described, please open an issue on the [anvi'o GitHub repository](https://github.com/merenlab/anvio/issues) or leave a comment below; both are read regularly and bug reports help us improve the tooling for everyone.

If you would like to **build a pangenome graph from your own genomes** rather than only analyzing the _Undatipelagibacter_ one described here, the [pangenome graph tutorial](https://merenlab.org/tutorials/undatipelagibacter-pangenome-graph/) walks through the same steps starting from raw FASTA files.

Thanks for reading, and feel free to reach out to me with questions, suggestions, or just to share what you discovered in your own pangenome graphs.
