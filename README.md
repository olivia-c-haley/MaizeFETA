# FETA — Functional Enrichment Tool for maize Annotations

FETA is a locally-hosted web application for functional enrichment analysis of maize gene lists. Paste a set of gene model IDs, select your annotation types, and FETA runs Fisher's Exact Tests across a wide range of functional databases to identify over- and under-enriched terms in your query relative to the whole-genome background.

---

## Features

- **B73 Reference Enrichment** across 17 annotation databases (GO, KEGG, CornCyc/MetaCyc, Reactome, Enzyme Commission, Pfam, scATAC, loci, traits, DeepLoc subcellular localization, InterProScan)
- **Non-Reference Enrichment** for all 25 NAM founder genotypes (B97, CML52, CML69, CML103, CML228, CML247, CML277, CML322, CML333, HP301, Il14H, Ki3, Ki11, Ky21, M37W, M162W, Mo18W, Ms71, NC350, NC358, Oh7B, Oh43, P39, Tx303, Tzi8) across GO, Enzyme Commission, Pfam, DeepLoc, and InterProScan annotations
- **Multiple Testing Correction** — Benjamini-Hochberg (FDR) or Bonferroni, configurable p-value cutoff
- **Three visualizations** per ontology result:
  - Bar chart (−log₁₀ adjusted p-value, colored by enrichment direction)
  - Dot plot (gene ratio × term, dot size = hit count, dual green/orange color scales for over/under enrichment)
  - CNET plot (bipartite force-directed network of terms and genes)
- **Toggle** to show/hide underenriched terms independently in each visualization
- **Other Analytics** tab with PSAURON protein-coding score distributions and Phylostratr evolutionary strata analysis, including Mann-Whitney U, Kolmogorov-Smirnov, and Chi-squared tests
- **Download** tabulated and image results as TSV, PNG, or SVG

---

## Project Structure

```
feta/
├── flask_render.py           # Flask application and all API routes
├── requirements.txt          # 
├── templates/
│   ├── analytics.html        # Other analytics page (e.g., PSAURON, Phylostratr distributions)
│   ├── api.html              # API documentation
│   ├── data_sources.html     # Data sources documentation
│   ├── enrichment.html       # Functional Enrichment module
│   ├── faq.html              # Frequently asked questions
│   ├── landing.html          # Landing/home page
│   └── rnaseq.html           # RNA-Seq Analysis Module
└── data/
    ├── genotypes.txt         # PREFIX → GENOTYPE mapping table
    ├── rnaseq_studies.txt    # A list of preloaded RNA-seq data
    ├── annotations/
    │   ├── {GENOTYPE}.tsv                                  # Background whole genome gene model list                        
    │   ├── {GENOTYPE}_background.txt
    │   ├── {GENOTYPE}_pannzer_go.tsv                       # GO Term annotations from PANNZER pipeline
    │   ├── {GENOTYPE}_gomap_go.tsv                         # GO Term annotations from GOMAP pipeline
    │   ├── {GENOTYPE}_entap_go.tsv                         # GO Term annotations from EnTAP pipeline
    │   ├── {GENOTYPE}_entap_kegg.tsv                       # KEGG Pathway annotations from EnTAP pipeline
    │   ├── {GENOTYPE}_e2p2_enzyme_commission.tsv           # Enzyme commission annotations from E2P2 pipeline
    │   ├── {GENOTYPE}_e2p2_pathways.tsv                    # Pathway annotations from E2P2 pipeline
    │   ├── {GENOTYPE}_pannzer_enzyme_commission.tsv        # Enzyme commission annotations from PANNZER pipeline
    │   ├── {GENOTYPE}_pfam.tsv                             # Protein domain annotations from Pfam
    │   ├── {GENOTYPE}_deeploc.tsv                          # Calculated DeepLoc 2.1 annotations
    │   ├── {GENOTYPE}_interproscan.tsv                     # Protein domain annotations from InterProScan software
    │   ├── {GENOTYPE}_psauron.tsv                          # PSAURON annotations from the PSAURON pipeline
    │   ├── {GENOTYPE}_phylostratr.tsv                      # Evolutionary conservation annotations from the phylostratr pipeline
    │   ├── B73_corncyc.tsv                                 # CornCyc pathway annotations (only available for B73 v5)
    │   ├── B73_reactome.tsv                                # Reactome pathway annotations (only available for B73 v5)
    │   ├── B73_scatac.tsv                                  # Single cell annotations (only available for B73 v5)
    │   ├── B73_loci.tsv                                    # Gene family annotations (only available for B73 v5)
    │   ├── B73_wallace_traits.tsv                          # Trait annotations from Wallace et al. (only available for B73 v5)
    │   └── atlas_traits_v5.tsv                             # Trait annotations from the GWAS Atlas (only available for B73 v5)
    └── rnaseq/               # Curated RNA-sequencing data processed using EdgeR

```

All annotation files are tab-separated with at minimum the columns `GENE_MODEL`, `LABEL`, and `NAME`. `GENE_MODEL` fields may contain semicolon-delimited lists of gene IDs for terms shared across multiple models.

---

## Installation

### 1. Clone the repository

```bash
git clone https://github.com/olivia-c-haley/MaizeFETA.git
cd MaizeFETA
```

### 2. Create conda environment (recommended)

```bash
conda create --name feta_env python=3.11
conda activate feta_env
```

### 3. Install dependencies

```bash
pip install -r requirements.txt
```

| Package | Purpose |
|---------|---------|
| Flask | Web framework and routing |
| pandas | TSV parsing and data manipulation |
| scipy | Fisher's Exact Test, Mann-Whitney U, KS test, KDE, Chi-squared |
| statsmodels | Benjamini-Hochberg and Bonferroni multiple testing correction |
| numpy | Numerical arrays for KDE grid computation |

Frontend libraries are loaded from CDN and require no installation:
- [D3.js](https://d3js.org/) — dot plots and CNET force graphs
- [Chart.js](https://www.chartjs.org/) — bar charts and KDE line charts

### 4. Add annotation data

FETA requires pre-built annotation TSV files under `data/annotations/` and `data/rnaseq/`. These are not bundled in the repository due to their size. Place your data files following the directory structure above. The `data/genotypes.txt` file should be a tab-separated table with columns `PREFIX` and `GENOTYPE`, e.g.:

```
PREFIX          GENOTYPE
Zm00001eb       B73
Zm00018ab       B97
Zm00019ab       CML52
...
```

---

## Running the App locally

```bash
python flask_render.py
```

Then open your browser to [http://127.0.0.1:5000](http://127.0.0.1:5000).

By default Flask runs in debug mode (set in `flask_render.py`). 

---

## Usage

### Enrichment Module Tutorial

From the FETA home page, navigate to the **Enrichment** page. The left sidebar holds a four-step form. The steps unlock in order: Step 3 stays greyed out until Step 1 is satisfied, because FETA cannot know which annotation sources are available until it knows which genome you are working in. Running Enrichment with FETA is designed to be simple and based on curated, maintained annotations. 

1. Select the background gene set. 
2. Paste your gene model IDs, one per line (e.g. `Zm00001eb000001`). 
3. Click **Load Genes** to validate your list against the background. 
4. Select one or more enrichment types (GO, KEGG, Pathways, etc.) and choose an annotation source per type. 
5. Set your p-value correction method and cutoff. 
6. Click **Run Enrichment**. 
7. Download the tables and figures. 

**Selecting the background gene set.** 
This is the single most consequential choice on the page. As general guidance: 
Select *Use Whole Genome Assembly* when your gene list could, in principle, have contained any gene in the genome: a list of genes in a QTL interval, a curated gene family, genes carrying a particular variant class.

Select *Upload a Custom Background* when your assay could only ever have returned a subset of genes. The common case is RNA-sequencing data; only genes expressed in your tissue and surviving your count filter were ever eligible to be called differentially expressed. Testing those DEGs against all 39,756 B73 gene models compares them against thousands of genes that were never in the running, which systematically inflates fold enrichment and deflates p-values — particularly for terms tied to tissue-specific biology. The correct background is the set of genes that passed your filter.

**Inputing your query/foreground gene set.** 
Input your gene models of interest, one on each line, into the text box provided. A background script launches automatically to verify the gene model identifiers and their coverage of the selected background; providing a gene set/foreground that is greater than 10% of the background will prompt a warning. The genome is also auto-detected from the ID prefix, and a warning will populate if there is a mix up.

**Choosing your test statistic.** 
The choice of Bonferoni versus Benjamini-Hochberg has trade-offs. 

- *Bonferroni* controls the family-wise error rate (the probability of even one false positive) and tends to be more conservative. 
- *Benjamini–Hochberg/FDR* controls the false discovery rate (the expected proportion of your significant results that are false) and tends to be the usual choice for exploratory enrichment.

The *p-value cutoffs* range from 0.1 (more conservative) to 0.0001 (less conservative). The cutoff is applied to the adjusted p-value; terms above it are not returned at all.


### RNA-Seq Analysis Module Tutorial
The RNA-Seq Analysis page was designed to use the outputs of RNA-sequencing data pipelines (e.g., EdgeR, DESeq) to tailor the selection of DEGs and extract subsets of gene models for functional enrichment. Users have the option to select from pre-loaded MaizeGDB Curated Datasets, which come from the RNA-sequencing data curated by Hayford et al. (2024) and is comprised of transcriptomic data from maize responses to various abiotic and biotic stress conditions in B73.

1. Select whether you'll **Upload RNA-seq Data** or select from **MaizeGDB's Curated Datasets**.
2. If using **MaizeGDB's Curated Datasets**, 
   - select the desired dataset, 
   - *Optionally* apply filters to reduce the number of genes in the background based on a metric (e.g. counts).
   - Then click the **Load** button. 
3. If selecting **Upload RNA-seq Data**: 
   - Map the datafile's columns to values required by FETA (Gene ID, Log Fold Change, and p-value OR FDR/Adj.p-value are *required*). 
   - *Optionally* apply filters to reduce the number of genes in the background based on a metric (e.g. counts).
   - Click **Generate Volcano Plot** to create the volcano plot. 
4. Adjust the threshold values for statistical significance (FDR/Adj. p-value) and effect size (logFC) according to your needs. 
5. Download the volcano plot and tabular data. 
6. Extract the Upregulated, Downregulated, or all DEGs by clicking on the associated tab. 
7. Send the query gene set and background to the other module by clicking on **Send to Enrichment** or **Send to Other Analytics**. 

**Filtering the data before generating the volcano plot**
Regardless if a pre-loaded or user-specified dataset is uploaded, FETA allows the user to filter the dataset using metrics like counts per million (e.g., CPM ≥ 1) and/or FDR before visualization. These thresholds are designed to define the background gene set used for functional enrichment analysis, rather than determining if a gene is differentially expressed. 

**Volcano plot**
Once the volcano plot is generated, the upregulated genes will appear with green coloring whereas the downregulated will appear as orange. These are calculated based on pre-defined cut-off values for log fold change (log2FC = ± 2) and the log-transformed statistic (i.e., -log10(FDR) = 2). You can change these cutoffs by either dragging the threshold lines directly on the volcano plot, or by manually entering the desired values on the panel to the left (under Threshold Lines). To highlight individual gene models, you can either select them directly in the plotting field or input the gene model identifier(s) as a list; the labels can be toggled on or off. 

**Sending DEGs for enrichment**
FETA will automatically detect the genome based on the gene model identifiers, and auto-populate the enrichment page with the gene set and background. Before auto-population, a background script verifies that the gene set is not more than 10% of the background, prompting a warning, explanation, and advice to experiment more with the thresholds.

### Other Analytics
The MaizeGDB FETA instance also includes an “Other Analytics” page, which is used to perform analyses that describe the evolutionary conservation of query gene models relative to the whole genome. The data for these analyses come from the PSAURON (Sommer, Zimin, and Salzberg 2025) and Phylostratr (Arendsee et al. 2019) programs and are available for B73 and the NAM founder genomes.

1. Navigate to **Other Analytics**
2. Paste your gene list and select PSAURON, Phylostratr, or both
3. Click **Run Analysis**
4. Results include score distribution plots, summary statistics, and statistical test results, downloadable as PNG, SVG, or TSV. 

**Downloadables**
The visualization output of the PSAURON Classification analysis includes a kernel density (KDE) plot showing the distribution of PSAURON continuous scores across the whole genome and the distribution of the continuous scores in the query gene set; the plot is downloadable as an image (PNG format). Several statistics are also provided and can be downloaded as a tab-delimited text file (TSV format). The Mann-Whitney U test and Kolmogorov-Smirnov tests are used to compare the continuous scores between the query gene set against the whole genome whereas the Chi-squared test is used to test for statistical differences in the binary classifications.

For the Phylostratr data, the proportion of genes in each stratum for the query and whole genome is visualized using a bar chart; the bar chart is downloadable in PNG format. Chi-squared tests are used to evaluate statistical significance between the query and whole-genome distributions, and within each stratum. The results of the global and per-stratum statistical comparisons can be downloaded as a TSV. 

---

## License

See `LICENSE` for details.
