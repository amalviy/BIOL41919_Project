# Run from the project root with Rscript --vanilla run_all.R
pkgs <- strsplit("tidyverse lubridate tigris sf ggplot2 modelr broom glm2 car spdep spatialreg patchwork tidymodels ranger rpart dplyr yardstick", " ")[[1]]
missing_pkgs <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing_pkgs)) stop("Install missing packages first: ", paste(missing_pkgs, collapse=", "))
stopifnot(packageVersion("dplyr") >= "1.1.0")
scripts <- sort(list.files("final_code", pattern = "[.]R$", full.names = TRUE))
stopifnot(length(scripts)==14, all(file.exists(file.path("data",c("temperature_raw.txt","precipitation_raw.txt","county-to-climdivs.txt","histoplasmosis.csv")))))
invisible(lapply(scripts, function(f) parse(file=f)))
for (folder in c("processed_data","results","figures","models")) {
  if (length(list.files(folder))) stop("Use a fresh extraction to avoid stale outputs in ",folder)
  dir.create(folder,showWarnings=FALSE)
}
paper_checks <- data.frame()
verify_value <- function(label, value, target, digits=0) {
  if(length(value)!=1L) value <- NA_real_
  ok <- isTRUE(is.finite(value) && abs(value-target) <= if(digits==0) 0 else 0.5*10^(-digits)+1e-10)
  paper_checks <<- rbind(paper_checks,data.frame(measure=label, observed=as.numeric(value), expected=target, matched=ok))
  write.csv(paper_checks,"results/paper_checks.csv",row.names=FALSE)
  if (!ok) message("CHECK DIFFERENCE: ", label)
}
for (stage_number in seq_along(scripts)) {
  message("Running ", scripts[stage_number])
  source(scripts[stage_number],local=.GlobalEnv,encoding="UTF-8")
  writeLines(capture.output(sessionInfo()),"results/sessionInfo.txt")
  if(stage_number==4){
    y <- final_data$incidence
    verify_value("National counties",length(y),3135)
    verify_value("Zero incidence",sum(y==0),310)
    verify_value("Mean",mean(y),418.1,1)
    verify_value("Median",median(y),241.6,1)
    verify_value("Null RMSE",sqrt(mean((y-mean(y))^2)),466.83,2)
    verify_value("Null MAE",mean(abs(y-mean(y))),344.10,2)
  }
  if(stage_number==7){
    table6 <- two_part_comparison
    for(k in 1:7){
      prefix <- c(paste0("M",0:5,":"),"Two-part")[k]
      row6 <- table6[startsWith(as.character(table6$Model),prefix),]
      verify_value(paste(prefix,"R2"),row6$R2,c(0,.064,.182,.183,.256,.277,.330)[k],3)
      verify_value(paste(prefix,"RMSE"),row6$RMSE,c(466.83,451.59,422.19,422.05,402.66,396.99,382.16)[k],2)
      verify_value(paste(prefix,"MAE"),row6$MAE,c(344.10,321.47,300.32,299.66,283.20,278.15,254.32)[k],2)
    }
  }
  if(stage_number==9){
    verify_value("Spatial counties",nrow(spatial_reg_data),3104)
    verify_value("Incidence Moran I",moran_incidence_mc$statistic,0.731,3)
    verify_value("Residual Moran I",moran_residuals_mc$statistic,0.566,3)
    verify_value("SEM AIC",AIC(spatial_sem),11270.22,2)
    verify_value("SAR AIC",AIC(spatial_sar),11227.35,2)
    verify_value("SDEM AIC",AIC(spatial_sdem),11225.47,2)
  }
  if(stage_number==10) verify_value("SA3 AIC reduction",with(spatial_antecedent_joint_tests,AIC_improvement[Model=="SA3"]),27.75,2)
  if(stage_number==11){
    verify_value("Training",nrow(ml_train),2479)
    verify_value("Testing",nrow(ml_test),625)
    verify_value("Shared states",length(base::intersect(ml_train$state,ml_test$state)),0)
    verify_value("Folds",nrow(ml_folds),5)
  }
  if(stage_number==12) verify_value("RF FS4 CV RMSE",with(ml_cv_final_comparison,Mean_fold_RMSE[Model=="Random Forest" & Feature_set=="FS4"]),1.642,3)
  if(stage_number==13){
    rf_row <- subset(ml_test_comparison,Model=="Random Forest" & Feature_set=="FS4")
    verify_value("RF FS4 test RMSE",rf_row$Test_RMSE,1.212,3)
    verify_value("RF FS4 test R2",rf_row$Test_R2,0.393,3)
    verify_value("RF FS4 RMSE reduction percent",rf_row$RMSE_improvement_percent,23.64,2)
  }
  if(stage_number==14) for(j in 1:4){
    h <- paste0("H",j)
    bh <- bio_primary_hypothesis_tests$P_adjusted[bio_primary_hypothesis_tests$Hypothesis==h]
    if(j==2) {
      verify_value("H2 adjusted p below 0.001",as.integer(bh < .001),1)
      verify_value("H2 lower CI",bio_primary_effect_sizes$Lower_percent[bio_primary_effect_sizes$Hypothesis==h],44.30,2)
      verify_value("H2 upper CI",bio_primary_effect_sizes$Upper_percent[bio_primary_effect_sizes$Hypothesis==h],78.26,2)
    } else verify_value(paste(h,"adjusted p"),bh,c(.0535,NA,.933,.0758)[j],if(j==3) 3 else 4)
    verify_value(paste(h,"percent change"),bio_primary_effect_sizes$Percent_change[bio_primary_effect_sizes$Hypothesis==h],c(9.87,60.39,-0.34,10.94)[j],2)
  }
}
if(!all(paper_checks$matched)) stop("Review differences in results/paper_checks.csv")
message("All selected values matched. See results/paper_checks.csv")
