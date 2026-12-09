##############################################################
## List of R packages requires in the 'minimal_output' mode ##
##############################################################
.libPaths( c( "/opt/software" , .libPaths() ) )

install.packages(
    "Rcpp",          # For C code running
    dependencies = TRUE,
    INSTALL_opts = '--no-lock',
    repos = "https://cran.uib.no/",
    lib = "/opt/software")

## CRAN packages:
required_packages_cran = c(
    "data.table",
    "BiocManager",
    "furrr",
    "optparse",
    "purrr",
    "tidyverse",
    "rlang",
    "jsonlite",
    "knitr",
    "kableExtra",
    "pander"
    )

message("; Installing these R packages from CRAN repository: ", required_packages_cran)
install.packages(
    required_packages_cran,
    repos = "https://cran.uib.no/",
    lib = "/opt/software")

## Bioconductor packages:
required_packages_bioconductor <- c(
    "mygene",         # Fetching UniProt IDs
    "orthogene"       # Fetching orthologs
    )

message("; Installing these R Bioconductor packages: ", required_packages_bioconductor)
BiocManager::install(
    required_packages_bioconductor,
    lib = "/opt/software")
