# Robust & Sparse Hierarchical Clustering

An **R implementation** of robust and sparse hierarchical clustering with optional dendrogram visualization.  
This method is designed for high-dimensional data where both **feature selection** and **outlier handling** are essential.

---

## Features

- **Sparse feature weighting**  
  Selects informative variables via **L1/L2 constraints**.

- **Robust observation weighting**  
  Downweights or flags outliers using **Local Outlier Factor (LOF)**.

- **Hierarchical clustering**  
  Performs clustering with **dynamic tree cut**.

- **Optional dendrogram visualization**  
  Highlights outliers in **red branches**.

---

## Method Overview

The algorithm alternates between:

1. Updating **variable weights** (sparse selection).  
2. Updating **observation weights** (robust outlier handling).  

This process continues until **convergence**, after which final clusters are produced using the most **informative features**.

---

## Installation

Clone the repository and install the required R packages:

```bash
git clone https://github.com/your-username/robust-sparse-hclust.git
cd robust-sparse-hclust
```
In R, install the dependencies:
```r
install.packages(c("cluster", "dynamicTreeCut", "DMwR", "stats"))
```
