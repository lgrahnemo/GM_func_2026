# ============================================================
# Associations between gut microbiota features and
# age-related outcomes using logistic regression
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
gm<-gm[gm$replicated_features==1,]

# ---------------------------------------------
# Analysis settings
# ---------------------------------------------

groups<-list(data)
groupnames<-c("study")
outcomes<-c("sarcopenia_signs", "sarcopenia")
exposures<-gm$exposure_ID 
models<-c("outcomes ~ age + sex + technical_factor + antibiotic_use + int_exposures")
modelname<-c("base")
outfile<-c("results_logistic_regressions.txt")
z<-qnorm(0.975)

results<-data.frame()

# ---------------------------------------------
# Run logistic regressions
# ---------------------------------------------

for(j in 1:length(exposures)){
  for(l in 1:length(outcomes)){
      for(k in 1:length(groups)){
      set<-groups[[k]]
      set$int_exposures<-int(set[,exposures[j]])
      set$outcomes<-set[,outcomes[l]]
      for(i in 1:length(models)){
        m<-glm(formula(models[i]), family=binomial,data=set)
        n<-length(m$y)        
        nevent<-sum(m$y)
        sm<-summary(m)
        beta<-sm$coefficients["int_exposures","Estimate"]
        SE<-sm$coefficients["int_exposures","Std. Error"]
        OR<-exp(beta)
        lci<-exp(beta-z*SE)
        uci<-exp(beta+z*SE)
        p<-sm$coefficients["int_exposures","Pr(>|z|)"]
        
        results <- rbind(results, data.frame(
          Set = groupnames[k],
          Outcome = outcomes[l],
          Model = models[i],
          Modelname = modelname[i],
          Exposure = exposures[j],
	  Exposure_type = gm$exposure_type[j], 
          beta = beta,
          SE = SE,
          OR = OR,
          LCI = lci,
          UCI = uci,
          p = p,
          n = n,
	  nevent = nevent          
        ))
      }
    }
  }
}

# ---------------------------------------------
# Multiple testing correction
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


