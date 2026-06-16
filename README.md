# EHM-Lab guidelines

This is a live document and work in progress.

- [Coding](#coding)
- [GitHub](#github)
    - [Preamble](#preamble)
    - [Starting a project](#starting-a-project)
    - [The project-template](#the-project-template)
        - [Contents](#contents)
    - [Finishing a project](#finishing-a-project)
- [EHM R utilities package](#ehm-r-utilities-package)
    - [Functions](#functions)
    - [Contributing to the utilities package](#contributing-to-the-utilities-package)

## Coding

- Follow good coding practices and [tidy style](https://style.tidyverse.org/)  
- Read code.R for additional coding practices and environment (RStudio) set-up  

## GitHub

### Preamble

All members of the ehm-lab github organization have "Read" access, and can fork all repositories. The repo creator or an org. owner can grant "Write" permissions to the ehm-lab repo. This permission grants the ability to process merge requests. Please exercise caution.

### Starting a project

- Create a new private repository  
	- Set ehm-lab as owner  
	- Using the project-template (as-is or modified) is optional but recommended  
- Work on the ehm-lab/repo, or on your own fork  
	- Resources from Github on [getting started](https://docs.github.com/en/get-started), [repositories](https://docs.github.com/en/repositories), and [pull requests](https://docs.github.com/en/pull-requests)  
	- [practical RStudio explainer on Git and GitHub](https://rfortherestofus.com/2021/02/how-to-use-git-github-with-r/)  
	
### The project-template

#### Contents

```
.git
.Rproj.user
analysis/
	.gitkeep
data/
	.gitkeep
global.R
outputs/
	.gitkeep
.gitignore
.Rhistory
functions.R
paths.R
packages.R
LICENSE
project-template.Rproj
README.md
```

The template is organised with three directories and four scripts. The directories and scripts are quite self-explanatory. The default license chosen is GPL.  
Two notes.   
- `global.R` sources `packages.R`, `functions.R`, and `paths.R`  
- `packages.R` installs and loads the `pacman` package, then installs and loads the ehm utilities package  

### Finishing a project

- Final [squash merge](https://docs.github.com/en/pull-requests/collaborating-with-pull-requests/incorporating-changes-from-a-pull-request/about-pull-request-merges), optionally removing commit history  
- Make the repository public  
- If applicable, add to README:  
	- repository DOI, [using Zenodo](https://coderefinery.github.io/github-without-command-line/doi/)  
	- article DOI  
	
## EHM R utilities package

This package lives in a public repository and can be downloaded with `pacman::p_load_gh("ehm-lab/ehmfuns")`.  
Everyone is encouraged to contribute. As this is structured like a package, contributing requires knowing the minimum about package development, answers to all questions are very likely in the resources linked.  

### Functions

`vd_fp(...)` adds user specific V_DRIVE root path to the argument by using an [environment variable](https://docs.posit.co/ide/user/ide/guide/environments/r/managing-r.html#renviron). For an easier set-up read function's help file.  
`copy_to_local()` uses native Windows and Mac utilities to copy-paste files (e.g. from the VDrive to the project's data directory) very fast even for massive files.  

### Contributing to the utilities package

- main resources: [writing R extensions](https://rstudio.github.io/r-manuals/r-exts/),  [packages](https://r-pkgs.org/), [function documentation](https://r-pkgs.org/man.html), and [roxygen2](https://roxygen2.r-lib.org/index.html)  
- you will need `install.packages(c("devtools", "roxygen2", "testthat", "knitr"))`  
- Minimal workflow to add a function  
	- write function in new or existing file in `R/` directory   
	- add roxygen comment  
	- `devtools::document()` to create documentation  
	- `devtools::load_all()` to load package locally  
		- now you can use the function and check what the documentation will look like with `?yourfunname`  
	- commit - push - etc...  
	
