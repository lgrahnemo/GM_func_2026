# ============================================================
# Associations between gut microbiota features and
# physical performance measures using linear regression
#
# Analysis code version: 1.0
# ============================================================

# ---------------------------------------------
# Functions 
# ---------------------------------------------

int<-function(x){
  return(qnorm((rank(x,na.last="keep")-0.5)/sum(!is.na(x))))
}

# ---------------------------------------------
# Input files
# ---------------------------------------------

data<-read.table("individual_participant_data.txt", sep="\t", dec=".", header=T)

gm<-read.table("GM_features.txt", sep="\t", dec=".", header=T)

# Run the line of code below only for analyses of replicated GM features.
# Omit the line below for discovery analyses.
gm<-gm[gm$replicated_features==1,]

# ---------------------------------------------
# Sex-specific transformation of grip strength
# ---------------------------------------------

women<-data[data$sex=="Female",]
men<-data[data$sex=="Male",]

women$Grip_int<-int(women$Grip)
men$Grip_int<-int(men$Grip)

data<-rbind(women, men)

# ---------------------------------------------
# Analysis settings
# ---------------------------------------------

groups<-list(data)
groupnames<-c("study")
outcomes<-c("SPPB", "Chair", "Gait", "Balance", "Grip_int")
exposures<-gm$exposure_ID 
models<-c("int_outcomes ~ age + sex + technical_factor + antibiotic_use + int_exposures")
modelname<-c("base")
z<-qnorm(0.975)
outfile<-c("results_linear_regressions.txt")

results<-data.frame()

# ---------------------------------------------
# Run linear regressions
# ---------------------------------------------

for(j in 1:length(exposures)){
  for(l in 1:length(outcomes)){
    for(k in 1:length(groups)){
      set<-groups[[k]]
      set$int_exposures<-int(set[,exposures[j]])
      set$int_outcomes<-int(set[,outcomes[l]])
      for(i in 1:length(models)){
        m<-lm(formula(models[i]), data=set)
        sm<-summary(m)
        n<-length(sm$residuals)
        beta<-sm$coefficients["int_exposures","Estimate"]
        SE<-sm$coefficients["int_exposures","Std. Error"]
        lci<-beta-z*SE
        uci<-beta+z*SE
        p<-sm$coefficients["int_exposures","Pr(>|t|)"]
                       
        results <- rbind(results, data.frame(
          Set = groupnames[k],
          Outcome = outcomes[l],
          Model = models[i],
          Modelname = modelname[i],
          Exposure = exposures[j],
          Exposure_type = gm$exposure_type[j], 
          beta = beta,
          SE = SE,
          LCI = lci,
          UCI = uci,
          p = p,
          n = n          
        ))
      }
    }
  }
}

# ---------------------------------------------
# Multiple testing correction - run this section only for exploratory analyses
# ---------------------------------------------

results$p_FDR <- ave(
  results$p,
  results$Set,
  results$Outcome,
  results$Model,
  results$Exposure_type,
  FUN = function(x) p.adjust(x, method = "BH")
)

# ---------------------------------------------
# Save results
# ---------------------------------------------

write.table(
  results,
  outfile,
  row.names = FALSE,
  col.names = TRUE,
  quote = FALSE,
  sep = "\t")
