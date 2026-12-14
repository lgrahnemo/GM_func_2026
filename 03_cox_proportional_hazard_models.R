# ============================================================
# Associations between gut microbiota features and
# age-related outcomes using Cox proportional hazards models
#
# Analysis code version: 1.0
# ============================================================

# ---------------------------------------------
# Read libraries
# ---------------------------------------------

library(survival)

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

# Exploratory analyses were restricted to replicated GM features.
gm<-gm[gm$replicated_features==1,]

# ---------------------------------------------
# Analysis settings
# ---------------------------------------------

fx<-c("death","hip_incident_fracture")
fu<-c("death_FollowUp_years","hip_FollowUp_years")
prev<-c("","hip_prevalent_fracture")
models<-c("dSurv ~ sex + age + technical_factor + antibiotic_use +")
modelnames<-c("base")
z<-qnorm(0.975)

# ---------------------------------------------
# Run Cox proportional hazards models - Alpha diversity
# ---------------------------------------------

exposure <- gm$exposure_ID[gm$exposure_type == "diversity"]

ix<-which(names(data) %in% exposure)
for(i in ix){
    data[,i]<-int(data[,i])
}

for(j in 1:length(fx)){
    print(j)
    event<-data[,fx[j]]
    time<-data[,fu[j]]
    dSurv<-Surv(time, event==1, type="right")
for(k in 1:length(models)){
    for(i in 1:length(exposure)){
        if(j==1){m<-coxph(formula(paste(models[k],exposure[i],sep="")),data=data)
            }else{m<-coxph(formula(paste(models[k],prev[j],"+",exposure[i],sep="")),data=data)}

        n<-m$n
        nevent<-m$nevent
        sm<-summary(m)
        last<-nrow(sm$coefficients)
        beta<-sm$coefficients[last,1]
        SE<-sm$coefficients[last,3]
        HR<-exp(beta)
        lci<-exp(beta-z*SE)
        uci<-exp(beta+z*SE)
        p<-sm$coefficients[last,5]

        if(i==1){result_j<-data.frame("Exposure"=exposure[i], "Set"="HUNT70+", "Outcome" = fx[j],"Model"=modelnames[k],"beta"=beta,"SE"=SE,
                                      "HR"=HR,"lci"=lci,"uci"=uci,"P"=p,"N"=n,"Nevent"=nevent)
        }else{result_j<-rbind(result_j,data.frame("Exposure"=exposure[i], "Set"="HUNT70+", "Outcome" = fx[j],"Model"=modelnames[k],"beta"=beta,"SE"=SE,"HR"=HR,"lci"=lci,"uci"=uci,"P"=p,"N"=n,"Nevent"=nevent))
        }
    }
    result_j$P_FDR <- p.adjust(result_j$P, method = "BH")
    if(k==1){result_k<-result_j}else{result_k<-cbind(result_k, result_j)}
    }
    if(j==1){results<-result_k}else{results<-cbind(results, result_k)}  
}

ix<-grep("Exposure", names(results))
ix<-ix[-1]
results<-results[,-ix]
names(results)<-gsub("\\.[0-9]+$", "", names(results))

write.table(results,"results_cox_proportional_hazards_models.txt", row.names=F, quote=F, sep="\t", )

# ---------------------------------------------
# Run Cox proportional hazards models - species
# ---------------------------------------------

exposure <- gm$exposure_ID[gm$exposure_type == "species"]

ix<-which(names(data) %in% exposure)
for(i in ix){
    data[,i]<-int(data[,i])
}

for(j in 1:length(fx)){
    print(j)
    event<-data[,fx[j]]
    time<-data[,fu[j]]
    dSurv<-Surv(time, event==1, type="right")
    for(k in 1:length(models)){
        for(i in 1:length(exposure)){
            if(i%%100==0){print(i)}
            if(j==1){m<-coxph(formula(paste(models[k],exposure[i],sep="")),data=data)
            }else{m<-coxph(formula(paste(models[k],prev[j],"+",exposure[i],sep="")),data=data)}

            n<-m$n
            nevent<-m$nevent
            sm<-summary(m)
            last<-nrow(sm$coefficients)
            beta<-sm$coefficients[last,1]
            SE<-sm$coefficients[last,3]
            HR<-exp(beta)
            lci<-exp(beta-z*SE)
            uci<-exp(beta+z*SE)
            p<-sm$coefficients[last,5]

            if(i==1){result_j<-data.frame("Exposure"=exposure[i],"Set"="HUNT70+", "Outcome" = fx[j],"Model"=modelnames[k],"beta"=beta,"SE"=SE,
                                          "HR"=HR,"lci"=lci,"uci"=uci,"P"=p,"N"=n,"Nevent"=nevent)
            }else{result_j<-rbind(result_j,data.frame("Exposure"=exposure[i], "Set"="HUNT70+", "Outcome" = fx[j],"Model"=modelnames[k],"beta"=beta,"SE"=SE,"HR"=HR,"lci"=lci,"uci"=uci,"P"=p,"N"=n,"Nevent"=nevent))
            }
        }
        result_j$P_FDR <- p.adjust(result_j$P, method = "BH")
        if(k==1){result_k<-result_j}else{result_k<-cbind(result_k, result_j)}
        
        }
    if(j==1){results<-result_k}else{results<-cbind(results, result_k)}
}
ix<-grep("Exposure", names(results))
ix<-ix[-1]
results<-results[,-ix]
names(results)<-gsub("\\.[0-9]+$", "", names(results))

write.table(results,"results_cox_proportional_hazards_models.txt", row.names=F, quote=F, sep="\t", col.names=F, append=T)

# ---------------------------------------------
# Run Cox proportional hazards models - KEGG modules
# ---------------------------------------------

exposure <- gm$exposure_ID[gm$exposure_type == "KEGG"]

ix<-which(names(data) %in% exposure)
for(i in ix){
    data[,i]<-int(data[,i])
}

for(j in 1:length(fx)){
    print(j)
    event<-data[,fx[j]]
    time<-data[,fu[j]]
    dSurv<-Surv(time, event==1, type="right")
    for(k in 1:length(models)){
        for(i in 1:length(exposure)){
            if(i%%100==0){print(i)}
            if(j==1){m<-coxph(formula(paste(models[k],exposure[i],sep="")),data=data)
            }else{m<-coxph(formula(paste(models[k],prev[j],"+",exposure[i],sep="")),data=data)}

            n<-m$n
            nevent<-m$nevent
            sm<-summary(m)
            last<-nrow(sm$coefficients)
            beta<-sm$coefficients[last,1]
            SE<-sm$coefficients[last,3]
            HR<-exp(beta)
            lci<-exp(beta-z*SE)
            uci<-exp(beta+z*SE)
            p<-sm$coefficients[last,5]

            if(i==1){result_j<-data.frame("Exposure"=exposure[i],"Set"="HUNT70+", "Outcome" = fx[j],"Model"=modelnames[k],"beta"=beta,"SE"=SE,
                                          "HR"=HR,"lci"=lci,"uci"=uci,"P"=p,"N"=n,"Nevent"=nevent)
            }else{result_j<-rbind(result_j,data.frame("Exposure"=exposure[i], "Set"="HUNT70+", "Outcome" = fx[j],"Model"=modelnames[k],"beta"=beta,"SE"=SE,"HR"=HR,"lci"=lci,"uci"=uci,"P"=p,"N"=n,"Nevent"=nevent))
            }
        }
        result_j$P_FDR <- p.adjust(result_j$P, method = "BH")
        if(k==1){result_k<-result_j}else{result_k<-cbind(result_k, result_j)}
        
        }
    if(j==1){results<-result_k}else{results<-cbind(results, result_k)}
}
ix<-grep("Exposure", names(results))
ix<-ix[-1]
results<-results[,-ix]
names(results)<-gsub("\\.[0-9]+$", "", names(results))

write.table(results,"results_cox_proportional_hazards_models.txt", row.names=F, quote=F, sep="\t", col.names=F, append=T)



