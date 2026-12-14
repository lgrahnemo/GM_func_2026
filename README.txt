ANALYSIS CODE - version 1.0

The scripts provided illustrate the statistical modelling used to assess associations between gut microbiota (GM) features and physical performance measures and age-related outcomes using the base models.

# The input file individual_participant_data.txt contains:
   - Continous outcome variables for linear regression analyses
   - Binary outcome variables for logistic regression analyses (0 = absence, 1 = presence)
   - Event indicators for Cox proportional hazards models (0 = censored, 1 = event) and corresponding follow-up times in years
   - Covariates for the base model
	- sex (categorical; female/male)
	- age (numerical)
	- antibiotic_use (0 = no use, 1 = use)
	- technical factor (categorical)
	- prevalent hip fracture (0 = no, 1 = yes), included as an additional covariate in analyses of incident hip fracture.
   - Alpha diversity measures (numerical variables)
   - Species relative abundances (numerical variables)
   - KEGG module abundances (numerical variables)

# The input file GM_features.txt contains the following columns:
   - exposure_ID: identifiers for the GM features, corresponding to column names in the participant-level data file
   - exposure_name: name of the GM feature
   - exposure_type: alpha diversity, species, or KEGG module
   - replicated_features: replication status (0 = not replicated, 1 = replicated)
 
# Selection of GM features
   - discovery analyses: included all eligible GM feature (2 alpha diversity measures, 552 species with >30% prevalence, 465 KEGG modules with >30% prevalence)
   - exploratory analyses: restricted to the replicated features

# Multiple testing correction was performed using:
   - Bonferroni (discovery/replication) calculated in Microsoft Excel (P > 0.05/number of tests)
   - the Benjamini–Hochberg procedure at a false discovery rate (FDR) of 5% (exploratory analyses).
     FDR adjustment was performed separately for each outcome and type of GM feature.

# Confidence intervals were calculated as β ± 1.96 × SE.



