# BayesianHybridDesign

Bayesian Hybrid Design and Analysis

## Install from GitHub

```r
install.packages("remotes")
remotes::install_github("zhaohualu/BayesianHybridDesign")
help(package="BayesianHybridDesign")
```

## Run the Shiny app

Install the optional app dependencies once, then launch the app from
the installed package.

```r
install.packages(c("DT", "future", "promises", "SAMprior", "shiny",
                   "shinydashboard", "shinyjs"))
shiny::runApp(system.file("shiny", "BayesianHybridDesign",
                          package = "BayesianHybridDesign", mustWork = TRUE))
```

