# BCC synthetic-data predictive modeling. Run this script first.
library(tidymodels)
library(glmnet)
library(ranger)
library(kernlab)
library(ggplot2)
set.seed(20261112)
raw <- read.csv('synthetic_BCC_residual_dataset.csv', stringsAsFactors = FALSE)
raw <- raw[, !names(raw) %in% c('patient_id','center_id','true_probability')]
raw$residual_bcc <- factor(ifelse(raw$residual_bcc == 1, 'Present','Absent'), levels=c('Present','Absent'))
for (nm in c('sex','anatomic_site','histologic_subtype')) raw[[nm]] <- factor(raw[[nm]])
# Solar elastosis is a nonlinear 4-level categorical predictor in the generator.
raw$solar_elastosis_grade <- factor(raw$solar_elastosis_grade)
# Other 0/1 predictors remain numeric; inflammatory grade is ordinal numeric.
split <- initial_split(raw, prop=.75, strata=residual_bcc)
train <- training(split); test <- testing(split)
folds <- vfold_cv(train, v=5, strata=residual_bcc)
base_rec <- recipe(residual_bcc ~ ., data=train) |>
  step_dummy(all_nominal_predictors()) |>
  step_zv(all_predictors()) |>
  step_normalize(all_numeric_predictors())
raw_rec <- recipe(residual_bcc ~ ., data=train) |>
  step_dummy(all_nominal_predictors()) |> step_zv(all_predictors())
model_specs <- list(
  Logistic=logistic_reg() |> set_engine('glm'),
  PCR=logistic_reg() |> set_engine('glm'),
  LASSO=logistic_reg(penalty=tune(),mixture=1) |> set_engine('glmnet'),
  Ridge=logistic_reg(penalty=tune(),mixture=0) |> set_engine('glmnet'),
  RandomForest=rand_forest(mtry=tune(),min_n=tune(),trees=500) |>
    set_engine('ranger',probability=TRUE) |> set_mode('classification'),
  SVM=svm_rbf(cost=tune(),rbf_sigma=tune()) |> set_engine('kernlab') |> set_mode('classification')
)
rec_pca <- base_rec |> step_pca(all_numeric_predictors(), num_comp=tune())
recs <- list(Logistic=base_rec,PCR=rec_pca,LASSO=base_rec,Ridge=base_rec,
             RandomForest=raw_rec,SVM=base_rec)
workflows <- purrr::map2(recs,model_specs, ~ workflow() |> add_recipe(.x) |> add_model(.y))
# Number of available components/dummy variables is determined from training data.
p <- ncol(bake(prep(base_rec),new_data=NULL)) - 1
pca_grid <- tibble(num_comp=seq_len(min(15,p)))
rf_grid <- tidyr::crossing(mtry=unique(pmax(1,pmin(p,c(2,4,8,12)))),min_n=c(5L,15L))
grids <- list(PCR=pca_grid,
  LASSO=tibble(penalty=10^seq(-4,0,length.out=12)),
  Ridge=tibble(penalty=10^seq(-4,2,length.out=12)),
  RandomForest=rf_grid,
  SVM=tidyr::crossing(cost=2^c(-1,1,3),rbf_sigma=2^c(-5,-3,-1)))
ctrl <- control_grid(save_pred=FALSE,verbose=TRUE)
final_workflows <- workflows
for (nm in names(grids)) {
  message('Tuning ',nm)
  tuned <- tune_grid(workflows[[nm]],resamples=folds,grid=grids[[nm]],
                     metrics=metric_set(roc_auc),control=ctrl)
  final_workflows[[nm]] <- finalize_workflow(workflows[[nm]],select_best(tuned,metric='roc_auc'))
}
fits <- purrr::map(final_workflows, ~fit(.x,data=train))
predictions <- purrr::imap_dfr(fits, function(fit,nm) {
  bind_cols(test['residual_bcc'],predict(fit,test,type='prob'),predict(fit,test,type='class')) |>
    mutate(model=nm)
})
performance <- predictions |> group_by(model) |> summarise(
  AUC=roc_auc_vec(residual_bcc,.pred_Present,event_level='first'),
  Accuracy=accuracy_vec(residual_bcc,.pred_class),
  Sensitivity=sens_vec(residual_bcc,.pred_class,event_level='first'),
  Specificity=spec_vec(residual_bcc,.pred_class,event_level='first'),
  Brier=mean((as.numeric(residual_bcc=='Present')-.pred_Present)^2),.groups='drop') |>
  arrange(desc(AUC))
write.csv(performance,'model_performance.csv',row.names=FALSE)
write.csv(predictions,'test_predictions.csv',row.names=FALSE)
# Deployment choice: transparent conventional logistic regression; comparison models are exploratory.
selected_fit <- fits$Logistic
saveRDS(selected_fit,'bcc_deployment_workflow.rds')
# Raw-unit adjusted ORs and Wald CIs from the unpenalized logistic regression.
# Solar elastosis is categorical, so contrasts compare grades to grade 0.
clinical_glm <- glm(residual_bcc ~ .,data=train,family=binomial())
# glm() models the second factor level ('Absent'); negate coefficients for Present odds.
sm <- summary(clinical_glm)$coefficients
or <- data.frame(term=rownames(sm),OR=exp(-sm[,1]),
                 CI_low=exp(-sm[,1]-1.96*sm[,2]),
                 CI_high=exp(-sm[,1]+1.96*sm[,2]),p_value=sm[,4],row.names=NULL)
write.csv(or,'adjusted_odds_ratios.csv',row.names=FALSE)
# Permutation importance on the untouched holdout
auc0 <- roc_auc_vec(test$residual_bcc,predict(selected_fit,test,type='prob')$.pred_Present,event_level='first')
importance <- purrr::map_dfr(setdiff(names(test),'residual_bcc'),function(v){
  set.seed(100 + match(v,names(test)))
  scrambled <- test; scrambled[[v]] <- sample(scrambled[[v]])
  auc1 <- roc_auc_vec(test$residual_bcc,predict(selected_fit,scrambled,type='prob')$.pred_Present,event_level='first')
  tibble(predictor=v,auc_drop=auc0-auc1)
}) |> arrange(desc(auc_drop))
write.csv(importance,'permutation_importance.csv',row.names=FALSE)
# Calibration and ROC figures; holdout used for evaluation, not tuning.
cal <- predictions |> mutate(bin=pmin(10L,pmax(1L,ceiling(.pred_Present*10)))) |>
  group_by(model,bin) |> summarise(predicted=mean(.pred_Present),
   observed=mean(residual_bcc=='Present'),n=n(),.groups='drop')
write.csv(cal,'calibration_bins.csv',row.names=FALSE)
p1 <- ggplot(cal,aes(predicted,observed,color=model))+geom_abline(slope=1,intercept=0,linetype=2,color='gray60')+
 geom_point(aes(size=n))+geom_line()+coord_equal(xlim=c(0,1),ylim=c(0,1))+
 labs(title='Calibration by model (synthetic holdout)',x='Mean predicted probability',y='Observed proportion')+theme_minimal()
ggsave('calibration.png',p1,width=9,height=6,dpi=180)
roc <- predictions |> group_by(model) |> roc_curve(residual_bcc,.pred_Present,event_level='first')
p2 <- ggplot(roc,aes(1-specificity,sensitivity,color=model))+geom_line(linewidth=1)+
 geom_abline(slope=1,intercept=0,linetype=2,color='gray60')+coord_equal()+
 labs(title='ROC curves (synthetic holdout)',x='1 - specificity',y='Sensitivity')+theme_minimal()
ggsave('roc.png',p2,width=9,height=6,dpi=180)
p3 <- ggplot(importance,aes(reorder(predictor,auc_drop),auc_drop))+geom_col(fill='#267d90')+coord_flip()+
 labs(title='Permutation importance: logistic model',x=NULL,y='Holdout AUC decrease after shuffling')+theme_minimal()
ggsave('predictor_importance.png',p3,width=9,height=6,dpi=180)
saveRDS(list(training=train,testing=test,performance=performance,importance=importance,
             calibration=cal,glm=clinical_glm), 'bcc_analysis_results.rds')
print(performance)
message('Training complete. Run shiny::runApp(".")')
