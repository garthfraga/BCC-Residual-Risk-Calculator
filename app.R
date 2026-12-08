library(shiny)
library(ggplot2)
if (!file.exists('bcc_deployment_workflow.rds')) stop('Run train_models.R first to create the model.')
fit <- readRDS('bcc_deployment_workflow.rds')
results <- readRDS('bcc_analysis_results.rds')
reference <- results$training
predictors <- setdiff(names(reference),'residual_bcc')
labels <- c(age='Age (years)',lesion_diameter_mm='Lesion diameter (mm)',
 biopsy_width_mm='Biopsy width (mm)',biopsy_depth_mm='Biopsy depth (mm)',
 sex='Sex',immunosuppressed='Immunosuppressed (0=no, 1=yes)',
 anatomic_site='Anatomic site',histologic_subtype='Histologic subtype',
 deep_transection='Deep transection (0=no, 1=yes)',
 peripheral_transection='Peripheral transection (0=no, 1=yes)',
 ulceration='Ulceration (0=no, 1=yes)',stromal_retraction='Stromal retraction (0=no, 1=yes)',
 inflammation_grade='Inflammation grade (0–3)',
 regression_fibrosis_at_margin='Regression/fibrosis at margin (0=no, 1=yes)',
 solar_elastosis_grade='Solar elastosis grade')
make_input <- function(nm){
 x <- reference[[nm]]; lab <- if(nm %in% names(labels)) labels[[nm]] else nm
 if(is.factor(x)) selectInput(nm,lab,choices=levels(x),selected=names(sort(table(x),decreasing=TRUE))[1])
 else if(all(unique(x) %in% c(0,1))) selectInput(nm,lab,choices=c('No'=0,'Yes'=1),selected=0)
 else if(nm=='inflammation_grade') sliderInput(nm,lab,min=0,max=3,value=1,step=1)
 else numericInput(nm,lab,value=round(median(x,na.rm=TRUE),1),min=min(x),max=max(x),step=if(nm=='age') 1 else .1)
}
ui <- fluidPage(
 tags$head(tags$style(HTML('.well{background:#f5f8fa} .alert-note{padding:12px;background:#fff2da;border-radius:6px;margin-bottom:15px}'))),
 titlePanel('Residual BCC Prediction — Research Demonstration'),
 div(class='alert-note',strong('Synthetic data only. '),'This tool is not clinically validated and must not guide treatment decisions.'),
 navbarPage(NULL,id='tab',
 tabPanel('Individual prediction',sidebarLayout(
  sidebarPanel(width=4,h4('Enter biopsy and patient features'),lapply(predictors,make_input)),
  mainPanel(width=8,h3('Estimated probability of residual BCC'),
   h2(textOutput('risk')),textOutput('classification'),
   plotOutput('riskplot',height='160px'),
   h4('How the input compares with a reference case'),
   tableOutput('comparison'),
   p('The fitted logistic regression estimates associations in simulated data. Probability is a model output, not a clinical risk estimate.')))),
 tabPanel('Model comparison',h3('Held-out test set (25%)'),tableOutput('performance'),
   fluidRow(column(6,plotOutput('roc')),column(6,plotOutput('calibration')))),
 tabPanel('Predictors and odds ratios',h3('Permutation importance'),plotOutput('importance',height='500px'),
   h3('Adjusted odds ratios (training set)'),
   p('ORs are expressed for residual BCC present. Continuous predictors use one-unit changes; solar elastosis uses grade 0 as reference.'),
   tableOutput('ors')),
 tabPanel('About',h3('Data and methodology'),
  p('1,000 simulated patients at 10 centers. The simulator assigns strong effects to lesion diameter, subtype, deep/peripheral transection, ulceration, and solar elastosis.'),
  p('75/25 stratified split. Fivefold training-only cross-validation for tuning. The Shiny calculator uses the interpretable logistic regression model.'),
  p('Patient ID, center ID, and simulator true_probability are excluded from model inputs to avoid leakage or deployment-inappropriate predictors.'),
  p('All performance estimates are synthetic and do not establish real-world accuracy, calibration, or clinical utility.'))
 ))
server <- function(input,output,session){
 new_patient <- reactive({
  x <- reference[1,predictors,drop=FALSE]
  for(nm in predictors){
   val <- input[[nm]]; req(!is.null(val))
   if(is.factor(reference[[nm]])) x[[nm]] <- factor(val,levels=levels(reference[[nm]]))
   else x[[nm]] <- as.numeric(val)
  }
  validate(need(all(vapply(x,function(z) all(!is.na(z)),logical(1))),'Enter valid values for every predictor.'))
  x
 })
 probability <- reactive({as.numeric(predict(fit,new_patient(),type='prob')$.pred_Present)})
 output$risk <- renderText(sprintf('%.1f%%',100*probability()))
 output$classification <- renderText(if(probability()>=.5) 'Model classification at 0.50 threshold: Residual BCC present' else 'Model classification at 0.50 threshold: Residual BCC absent')
 output$riskplot <- renderPlot({
  ggplot(data.frame(x='Predicted probability',p=probability()),aes(x,p))+geom_col(width=.45,fill='#267d90')+
  coord_flip()+ylim(0,1)+labs(x=NULL,y='Probability of residual BCC')+theme_minimal(base_size=13)
 })
 output$comparison <- renderTable({
  x <- new_patient()
  keys <- c('age','lesion_diameter_mm','histologic_subtype','deep_transection','peripheral_transection','ulceration','solar_elastosis_grade')
  data.frame(Predictor=keys,Entered=vapply(keys,function(k)as.character(x[[k]][1]),character(1)),
   stringsAsFactors=FALSE)
 },striped=TRUE)
 output$performance <- renderTable({
  z<-results$performance; z[-1] <- lapply(z[-1],function(x)round(x,3));z
 },striped=TRUE)
 output$roc <- renderPlot({
  d<-read.csv('test_predictions.csv'); d$residual_bcc<-factor(d$residual_bcc,levels=c('Present','Absent'))
  library(yardstick); library(dplyr)
  curves<-d |> group_by(model) |> roc_curve(residual_bcc,.pred_Present,event_level='first')
  ggplot(curves,aes(1-specificity,sensitivity,color=model))+geom_line(linewidth=1)+geom_abline(slope=1,intercept=0,linetype=2)+coord_equal()+theme_minimal()+labs(title='ROC curves',x='False positive rate',y='Sensitivity')
 })
 output$calibration <- renderPlot({
  ggplot(results$calibration,aes(predicted,observed,color=model))+geom_abline(slope=1,intercept=0,linetype=2)+geom_point(aes(size=n))+geom_line()+coord_equal(xlim=c(0,1),ylim=c(0,1))+theme_minimal()+labs(title='Calibration',x='Mean predicted',y='Observed proportion')
 })
 output$importance <- renderPlot({
  ggplot(results$importance,aes(reorder(predictor,auc_drop),auc_drop))+geom_col(fill='#267d90')+coord_flip()+theme_minimal()+labs(x=NULL,y='AUC decrease after permutation')
 })
 output$ors <- renderTable({
  m<-results$glm; s<-summary(m)$coefficients
  z<-data.frame(Predictor=rownames(s),OR=exp(-s[,1]),Lower95=exp(-s[,1]-1.96*s[,2]),Upper95=exp(-s[,1]+1.96*s[,2]),row.names=NULL)
  z[,2:4]<-lapply(z[,2:4],function(v)round(v,2));z
 },striped=TRUE)
}
shinyApp(ui,server)
