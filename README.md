# Steroid Hormone Receptor & Aromatase Expression in the Songbird Motor Pathway

Downstream single-cell multiome (snRNA-seq + snATAC-seq) analysis in R examining the expression of androgen and estrogen signaling genes (**`AR`**, **`CYP19A1`**, **`ESR1`**, and **`ESR2`**) across excitatory and inhibitory neuronal populations in the female songbird motor pathway.

## Biological Context
* **`AR` (Androgen Receptor):** Responds to testosterone signaling in target neurons.
* **`CYP19A1` (Aromatase):** Converts testosterone into estrogen locally within the brain.
* **`ESR1` & `ESR2` (Estrogen Receptors Alpha & Beta):** Mediate downstream estrogen signaling and transcriptional regulation.
* **Cell-Type Focus:** Compares expression across the full brain dataset, **glutamatergic** excitatory neurons (`SLC17A6+`), and immature glutamatergic neuroblasts (`Glut-NB`), while separating out inhibitory **GABAergic** populations (`GAD1+`).

## Analysis & Curation Workflow
1. **Reference Purity Audit:** Evaluates Seurat WNN clusters (`C1`–`C23`) against transferred snRNA reference labels (`cluster_snrna`) to quantify label agreement and flag split or low-purity clusters.
2. **Canonical Marker Verification:** Uses `DotPlot` and `ComplexHeatmap` visualizations of broad cell-class markers (`SLC17A6`, `GAD1`, `SOX4`, `EOMES`, `SLC1A2`, `MBP`, `PLP1`, `PDGFRA`, `CSF1R`, `SPEF2`) alongside RNA and mitochondrial QC metrics.
3. **Manual Curation & Sub-Clustering:** Assigns evidence-backed cell-type labels, filters out the single-cell artifact (`C22`), exports a per-cluster evidence table, and sub-clusters ambiguous groups (`C10`/`C14` and `C8`) at higher resolution.
4. **Targeted Hormone-Gene Visualization:** Generates UMAPs, DotPlots, and FeaturePlots on normalized `SCT` expression across the full dataset, glutamatergic neurons only, and glutamatergic neuroblasts (`Glut-NB`).

## Key Findings
* **`CYP19A1` enrichment:** Strongly concentrated in `Glut-DACH2-1` excitatory neurons, identifying this subtype as a primary site of local testosterone-to-estrogen conversion.
* **Receptor distribution:** `AR` is broadly expressed across mature excitatory and inhibitory neuron subtypes, whereas `ESR2` is enriched in `Glut-CACNA1H-2` and `ESR1` is highest in microglia, ependymal cells, and `GABA-MGE-PVALB` interneurons.
* **Developmental timing:** Newborn excitatory neuroblasts (`Glut-NB`) lack strong `AR` and `ESR1` expression compared to mature glutamatergic clusters.

## Key Figures

### Cell-Type Marker Verification & Curated UMAP
![Marker Genes by Cluster](figures/01_marker_genes_heatmap.png)
![Full Dataset Curated UMAP](figures/02_full_dataset_umap.png)

### Hormone Receptor & Aromatase Expression
![Full Dataset Hormone DotPlot](figures/03_full_dataset_dotplot.png)
![Glutamatergic Neurons Hormone DotPlot](figures/04_glutamatergic_dotplot.png)

## Setup & Data Availability
Raw sequencing files and processed Seurat objects (`.qs2`) are excluded from this repository. To run the scripts locally on the processed object:
1. Copy `config.example.R` to `config.R` and set `out_root` to your local analysis directory.
2. Ensure `Seurat`, `qs2`, `dplyr`, `ggplot2`, `ComplexHeatmap`, and `circlize` are installed.
3. Run `scripts/hormone_receptor_curation_and_plots.R`.
