# The intracellular ecology of mobile genetic elements

This repository contains the data tables and scripts used for **Figure 2** and **Box 2 (Figure I)** in the review *The intracellular ecology of mobile genetic elements* (Gama et al.).

## Installation and usage

```bash
git clone https://github.com/nachodeq/Intracellular_ecology_MGE.git
cd Intracellular_ecology_MGE

# Create conda environment with R and Python dependencies
conda env create -f environment.yml
conda activate intracellular-ecology-mge

# Run analyses
Rscript Figure_2/figure2.R
python3 Box_2/figureI.py
```

## Figure 2

Analyses were performed on the collection of 2,478 complete bacterial genomes (95 species across 9 genera) from Ramiro-Martínez et al. (2025). Plasmid taxonomic units (PTUs) were obtained from the same work, phages were predicted with geNomad and classified at the family level using vConTACT3, and insertion sequences (ISs) were detected with digIS.

`Figure_2/figure2.R` uses `tidyverse`, `vegan`, `colorspace`, and `patchwork` in R to compute diversity metrics from the genome-level presence/absence matrices in `Figure_2/` and plot:
- **Figure 2a**: species accumulation curves (`specaccum`) for plasmids, phages, and ISs.
- **Figure 2b**: relative frequency of the top 3 PTUs per genus.
- **Figure 2c**: observed richness of phage families per genome.
- **Figure 2d**: NMDS (`metaMDS`) and PERMANOVA (`adonis2`) from binary Jaccard distances (`vegdist`) of ISs.

## Box 2 (Figure I)

`Box_2/figureI.py` uses `numpy`, `pandas`, `scipy`, `matplotlib`, and `biopython` in Python to plot both panels from the files in `Box_2/`:
- **Figure Ia**: fitness landscape of pOXA-48 across 35 clinical *Klebsiella pneumoniae* and *Escherichia coli* hosts ordered along their Mashtree phylogeny, compiled from Fernández-Calvet et al. (2023), Sastre-Domínguez et al. (2024), and Calvo-Villamañán et al. (2025).
- **Figure Ib**: reaction norms of 52 plasmid-dependent alphatectiviruses across 13 bacterial hosts and the 16S rRNA host cladogram, adapted from Quinones-Olvera et al. (2024).
