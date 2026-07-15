# T2B-ctDMDTL

## Tissue-to-Blood Deep Transfer Learning for ctDNA-Based Breast Cancer Molecular Subtyping

This repository contains the source code for T2B-ctDMDTL, a tissue-to-blood transfer learning framework for noninvasive breast cancer molecular subtyping using ctDNA-derived mutation profiles.

The framework integrates cross-compartment driver gene identification, functionally relevant driver gene selection, protein-protein interaction (PPI) network propagation, smoothed mutation matrix construction, tissue-derived autoencoder pretraining, and ctDNA-based subtype classification. The final model transfers tissue-derived mutation representations to blood-derived ctDNA profiles for classifying breast cancer into HR+, HER2+, and TNBC subtypes.

## Overview

Breast cancer molecular subtyping is essential for treatment selection, but tissue-based profiling is limited by invasive sampling and tumor heterogeneity. ctDNA mutation profiling provides a minimally invasive alternative; however, mutation sparsity and limited labeled blood cohorts remain major barriers to reliable subtype classification.

T2B-ctDMDTL was developed to address these challenges by:

1. Identifying driver genes supported by both tissue and plasma mutation profiles;
2. Selecting functionally relevant driver genes associated with subtype-related pathways;
3. Generating FRDG-centered smoothed mutation matrices using PPI network propagation;
4. Pretraining an autoencoder on tissue-derived mutation profiles;
5. Transferring tissue-derived representations to ctDNA profiles;
6. Training a frozen-encoder XGBoost classifier for breast cancer subtype prediction.
