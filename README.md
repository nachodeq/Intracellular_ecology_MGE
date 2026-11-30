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

## Software references

- **geNomad**: Camargo, A.P. et al. (2023) Identification of mobile genetic elements with geNomad. *Nat. Biotechnol.* 42, 1303-1312. https://doi.org/10.1038/s41587-023-01953-y
- **vConTACT3**: Bolduc, B. et al. (2025) Machine learning enables scalable and systematic hierarchical virus taxonomy. *Nat. Biotechnol.* https://doi.org/10.1038/s41587-025-02946-9
- **digIS**: Puterová, J. & Martínek, T. (2021) digIS: towards detecting distant and putative novel insertion sequence elements in prokaryotic genomes. *BMC Bioinformatics* 22, 258. https://doi.org/10.1186/s12859-021-04177-6
- **Mashtree**: Katz, L.S. et al. (2019) Mashtree: a rapid comparison of whole genome sequence files. *J. Open Source Softw.* 4, 1762. https://doi.org/10.21105/joss.01762
- **vegan**: Oksanen, J. et al. (2026) vegan: Community Ecology Package. https://doi.org/10.32614/CRAN.package.vegan
- **tidyverse**: Wickham, H. et al. (2019) Welcome to the tidyverse. *J. Open Source Softw.* 4, 1686. https://doi.org/10.21105/joss.01686
- **colorspace**: Zeileis, A. et al. (2020) colorspace: A Toolbox for Manipulating and Assessing Colors and Palettes. *J. Stat. Softw.* 96, 1-49. https://doi.org/10.18637/jss.v096.i01
- **patchwork**: Pedersen, T.L. (2025) patchwork: The Composer of Plots. https://doi.org/10.32614/CRAN.package.patchwork
- **NumPy**: Harris, C.R. et al. (2020) Array programming with NumPy. *Nature* 585, 357-362. https://doi.org/10.1038/s41586-020-2649-2
- **pandas**: The pandas development team (2020) pandas-dev/pandas: Pandas. https://doi.org/10.5281/zenodo.3509134
- **SciPy**: Virtanen, P. et al. (2020) SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nat. Methods* 17, 261-272. https://doi.org/10.1038/s41592-019-0686-2
- **Matplotlib**: Hunter, J.D. (2007) Matplotlib: A 2D graphics environment. *Comput. Sci. Eng.* 9, 90-95. https://doi.org/10.1109/MCSE.2007.55
- **Biopython**: Cock, P.J.A. et al. (2009) Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics* 25, 1422-1423. https://doi.org/10.1093/bioinformatics/btp163
