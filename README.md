#  A practical guide for Bayesian spatio-temporal small area estimation for urban analytics

This repository contains data and code for Bayesian spatio-temporal small area estimation for urban analytics 
<!--  
## Description

This folder contains data and R scripts to accompany the paper 
-->

##  Repository Structure

Each of the main methods is wrapped into a .qmd  file. 
In R, to extract the R code from the file, just 
type
```{r}
knitr::purl('filename.qmd')
 ```

The main files are: 
1. direct-estimation.qmd
2. area-sae-fh.qmd
3. unit-sae-mrp.qmd
4. unit-sae-summ.qmd
5. diagnostic.qmd


## Folder Description

* Data/ contains  geography files, and in the subfolder Clean/ all the relevant data files, adjacency matrix and population data.
* sim_output/ contains the code that generates the semi-synthetic data set. 
* output/  is the folder that stores all the estimates and results  from each model fit.
* docs/ contains a set of subfolders related to all the  methods, with figures and  all the relevant  HTML files  and additional images and files for the GitHub page.
* assets/  contains additional images and icons the GitHub page.

## Getting Started

### Dependencies

* The code runs on  R 4.6.2 
* `INLA` https://www.r-inla.org/ 
 ```{r}
  install.packages("INLA", repos=c(getOption("repos"), INLA="https://inla.r-inla-download.org/R/stable"), dep=TRUE)
  ```

## Authors

* [Anna Freni Sterrantino](mailto:afrenisterrantino@turing.ac.uk).
* [Thehuan Hoang](mailto:the-huan.hoang.23@ucl.ac.uk).


## License

This work is licensed under the MIT license (code) and Creative Commons Attribution 4.0 International license (for documentation). You are free to share and adapt the material for any purpose, even commercially, as long as you provide attribution (give appropriate credit, provide a link to the license, and indicate if changes were made) in any reasonable manner, but not in any way that suggests the licensor endorses you or your use, and with no additional restrictions.


