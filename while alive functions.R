##################################################
#rho values estimation
#

rho_estim <- function(data, times,indiv=FALSE,death.code=2){  
  #required data set organization: id, start, stop, status(0,1,2)
  #indiv=T option returns r2 and IPCW weight for each individual at each time point
  
  data$death <- data$status==2
  data$event <- data$status==1
  data$cens <- data$status==0

  
  if(missing(times))times_report <- sort(unique(data$stop))   # the times at which R2 is reported
  else {
    times_report <- times[times<=max(data$stop)]      # if not given, R2 is reported at all times until maximum observed time
    times_report <- times_report[times_report>0]
  }
  
  gfit <- survfit(Surv(start,stop,cens)~1,data=data)     # censoring distribution G
  
  ntr <- length(times_report)   #a loop over times to report - makes sense if few times
  r2ti <- r2tiy <- matrix(NA,nrow=length(unique(data$id)),ncol=ntr)  #r2 in time for each individual and the weights
  for(it in 1:ntr){
    #censor at this time, datac is the censored data set:
    datac <- data[data$start<times_report[it],]       #limit to the intervals that start before the censoring time
    datac$event[datac$stop>times_report[it]] <- 0
    datac$death[datac$stop>times_report[it]] <- 0
    datac$cens[datac$stop>times_report[it]] <- 1
    datac$stop <- pmin(datac$stop,times_report[it])
    
    #count events by this time
    tempdata <- datac %>% group_by(id) %>% summarise(events=sum(event),death=sum(death),time=(max(stop)-min(start)),cens_before=(max(stop)<times_report[it])*(sum(death)==0))  
    #get weights
    gfit_c <- summary(gfit,times=unique(c(tempdata$time[tempdata$death==1],times_report[it])))                   # at times when a person goes out
    weight <- 1/gfit_c$surv                                    # the weights are at times when someone dies
    
    #assign the weights to each individual
    ToBeMerged <- data.frame(weight=weight,time=gfit_c$time)
    tempdata <- merge(tempdata,ToBeMerged,by="time",all.x=T)  #get 1/g(time of death)
    tempdata$weight[tempdata$cens_before==1] <- 0             #get 0 if already censored
    tempdata <- tempdata[order(tempdata$id),]
    
    r2tiy[,it] <- tempdata$weight                             #weight for each individual at each time
    r2ti[,it] <-  tempdata$r2 <- tempdata$events/tempdata$time               #R2 for each individual at each time
  }
  r2m <- apply(r2ti*r2tiy ,2,mean)
  if(indiv) list(id=tempdata$id,times=times_report,rho=r2ti,weight=r2tiy)
  else data.frame(times=times_report,rhom=r2m)
  
}


##################################################
#pseudo values estimation
#

rho_pestim <- function(data, times,death.code=2){  
   data$death <- data$status==2
  data$event <- data$status==1
  data$cens <- data$status==0

  
  if(missing(times))times_report <- sort(unique(data$stop))   # the times at which R2 is reported
  else {
    times_report <- times[times<=max(data$stop)]      # if not given, R2 is reported at all times until maximum observed time
    times_report <- times_report[times_report>0]
  }
   
  gfit <- survfit(Surv(start,stop,cens)~1,data=data)     # censoring distribution G
  #gfit_all <- summary(gfit,times=tall)                   # at all times (death, event or censoring)
  
  #times_report + times of death:
  datad <- data %>% group_by(id) %>% summarise(cens=sum(cens),death=sum(death),time=(max(stop)-min(start)))  
  event <- datad$cens  #censoring status (1-)
  time <- datad$time   #censoring time
  tmax <- c(datad$time[datad$death==1], times_report)  #times of reporting: all times of death before last tji and all tji
  tmax <- tmax[tmax<=max(times_report)]             #throw out all larger than last tji
  tmax <- sort(unique(tmax))               #make them unique
  outw <- pseudosurvC(datad,tmax)
  wei <- outw$pseudo
  
  gfit_c <- summary(gfit,times=tmax)                   # at times when a person goes out
  
  
  #first - a matrix of all individuals, at all time points
  # s_id <- sort(unique(data$id))       #pointer to id-s - rows in the matrix
  #s_tall <- sort(unique(tall))        #pointer to times - columns in the matrix
  nid <- length(unique(data$id))
  ntr <- length(times_report)   #a loop over times to report - makes sense if few times
  r2ti <- matrix(NA,nrow=nid,ncol=ntr)  #r2 in time for each individual and the weights
  rip <-  matrix(NA,nrow=nid,ncol=ntr)
  for(it in 1:ntr){
    #censor at this time:
    datac <- data[data$start<times_report[it],]
    datac$event[datac$stop>times_report[it]] <- 0
    datac$death[datac$stop>times_report[it]] <- 0
    datac$cens[datac$stop>times_report[it]] <- 1
    datac$stop <- pmin(datac$stop,times_report[it])
    
    tempdata <- datac %>% group_by(id) %>% summarise(events=sum(event),death=sum(death),time=(max(stop)-min(start)),cens_before=(max(stop)<times_report[it])*(sum(death)==0))  
    
    row_indices <- match(tempdata$id,outw$id)   #the row that I need
    col_indices <- match(tempdata$time,outw$time)   #the row that I need, will be NA if not death time
    col_indices[tempdata$cens_before==1] <- NA    #set to NA also if this person was censored (at a death time of another individual)
    #col_indices <- col_indices[!is.na(col_indices)]
    
    wei_wide <- 1/wei[,col_indices]
    wei_wide[is.na(wei_wide)] <- 0
    diag(wei_wide) <- 0  #we do not need ri
    wei_wide <- wei_wide[,which(!is.na(col_indices))]    #the censored cases can be excluded (weights are 0 anyway)
    r2ti_vec <- (tempdata$events/tempdata$time)[tempdata$cens_before!=1]
    
    r2m_p <- wei_wide %*% r2ti_vec   #(n-1)*mean(r2(-i))
  
    
    wei_tot <- 1/gfit_c$surv[col_indices] 
    wei_tot[is.na(wei_tot)] <- 0                #setting the censored to 0
    #wei_tot[tempdata$cens_before==1] <- 0           #setting the censored to 0
    wei_tot <- wei_tot[wei_tot!=0]
    r2m_t <- sum(wei_tot * r2ti_vec)
  
    
    rip[,it] <- rep(r2m_t,nid) - r2m_p
    
    
  }
  
  list(times=times_report,pseu=rip,id=tempdata$id)
  
}


rho_estim_WA <- function(data, times,death.code=2){ 
  #a wrapper function enabling rho(t) estimation at a single time-point with WA_recurrent function
  #required data set organization: id, start, stop, status(0,1,2)
  #indiv=T option returns r2 and IPCW weight for each individual at each time point
  require(mets)
  data$phantom <- rep(1,nrow(data))
  k <- min(nrow(data),10)    #add 5 phantom lines, just to guarantee 2 groups
  temp <- data[1:k,]
  temp$phantom <- 2
  temp$id <- (nrow(data)+1):(nrow(data)+k)
  #temp$status <- sample(temp$status,size=nrow(temp),replace=F)
   data_new <-  rbind(data, temp)
 data_new$phantom <- as.factor(data_new$phantom)
 
 #data_new <- data
 #data_new$phantom <- data_new$treatment
 opt <- options()$warn
 options(warn=-1)
 
 out <- matrix(NA,nrow=length(times),ncol=5)
 for(it in 1: length(times)){
 dd <- WA_recurrent(Event(start,stop,status)~phantom+cluster(id),data_new,time=times[it],death.code=2)
  out[it,] <- summary(dd)$meanpt$coefmat[1,]
 }
 options(warn= opt)
 out <- data.frame(cbind(times,out))
 names(out) <- c("Time","Estimate","Std.Err","2.5%","97.5%","P-value") 
 
 out
}


rho_WA_mean <- function(data, times,death.code=2){ 
  #a wrapper function comparing mu and exposure weighted version
  #required data set organization: id, start, stop, status(0,1,2)
  #1 time point only!!
  require(mets)
  data$phantom <- rep(1,nrow(data))
  k <- min(nrow(data),10)    #add 5 phantom lines, just to guarantee 2 groups
  temp <- data[1:k,]
  temp$phantom <- 2
  temp$id <- (nrow(data)+1):(nrow(data)+k)
  #temp$status <- sample(temp$status,size=nrow(temp),replace=F)
  data_new <-  rbind(data, temp)
  data_new$phantom <- as.factor(data_new$phantom)
  
  #data_new <- data
  #data_new$phantom <- data_new$treatment
  opt <- options()$warn
  options(warn=-1)
  
  out <- matrix(NA,nrow=1,ncol=5)
  wout <- matrix(NA,nrow=2,ncol=5)
     dd <- WA_recurrent(Event(start,stop,status)~phantom+cluster(id),data_new,time=times[it],death.code=2)
    out_mu <- summary(dd)$meanNtD$coefmat[1,]
    out_mu_p <- summary(dd)$meanNtD.test$coefmat[1,]
    out_exp <- summary(dd)$ratio$coefmat[1,]
    out_exp_p <- summary(dd)$test.ratio$coefmat[1,]
  options(warn= opt)
  names(out_mu_p) <- names(out_mu) <- names(out_exp) <- names(out_exp_p) <-  c("Estimate","Std.Err","2.5%","97.5%","P-value") 
  
  list(out_mu=out_mu,out_mu_p=out_mu_p,out_exp_p=out_exp_p,out_exp=out_exp)
}



#AUXILIARY FUNCTIONS
##################################################
#####################################################
#pseudosurvC - same as pseudo library, just changed for our purposes (I need G)
#GEEM


pseudosurvC <- function (datad,tmax) 
{
  #datad <- data %>% group_by(id) %>% summarise(cens=sum(cens),death=sum(death),time=(max(stop)-min(start)))  
  event <- datad$cens  #censoring status (1-)
  time <- datad$time   #censoring time
  #tmax <- c(datad$time[datad$death==1], tji)  #times of reporting: all times of death before last tji and all tji
  #tmax <- tmax[tmax<=max(tji)]             #throw out all larger than last tji
  #tmax <- sort(unique(tmax))               #make them unique
  ltmax <- length(tmax)
  howmany <- nrow(datad)
  lid <- length(unique(datad$id))
  if(howmany!=lid)stop("something wrong with ids")
  pseudo <- data.frame(id = datad$id, time = datad$time, event = datad$cens)
  pseudo <- pseudo[order(pseudo$time, -pseudo$event), ]  #ordered in time
  tu <- unique(pseudo$time[pseudo$event == 1])
  tu <- tu[tu<=max(tmax)]      #not interested in times after last tji
  ltu <- length(tu)
  if(ltu==0)
  {
    KM.omit <- matrix(1,ncol=ltmax,nrow=nrow(datad))
  }
  else{
    tu <- matrix(tu, byrow = TRUE, ncol = ltu, nrow = ltmax)
    tgiven <- matrix(tmax, byrow = FALSE, ncol = ltu, nrow = ltmax)
    inx <- apply(tgiven >= tu, 1, sum)
    KM.omit <- pseudo:::surv.omit(pseudo)
    KM.omit <- cbind(1,KM.omit)                  #add ones before the first time that sth happens
    KM.omit <- KM.omit[, inx+1, drop = FALSE]    #get values at the right time points (+1 because of the first column)
  }
  pseu <- as.data.frame(KM.omit)
  row.names(pseu) <- pseudo$id
  names(pseu) <- paste("time", tmax, sep = ".")
  out <- NULL
  out$time <- tmax
  out$pseudo <- as.matrix(pseu[order(pseudo$id), ])
  out$id <- pseu$id[order(pseudo$id)]
  return(out)
}



#FUNCTIONS needed for sqrt link
sqrt_link <- list(
  linkfun = function(mu) sqrt(mu),
  linkinv = function(eta) eta^2,
  mu.eta  = function(eta) 2 * eta,
  valideta = function(eta) all(eta > 0),
  name = "sqrt"
)


sqrt3_link <- list(
  linkfun = function(mu) (mu)^(1/3),
  linkinv = function(eta) eta^3,
  mu.eta  = function(eta) 3 * (eta)^2,
  name = "sqrt3"
)













myGaussian <- function(link = "sqrt") {
  # Check link argument if needed; here we assume it's "sqrt or sqrt3"
  if (!(link == "sqrt" | link == "sqrt3") ) stop(paste("Link:", link, " not implemented (use sqrt or sqrt3)"))
  
  linkfun  <- ifelse(link == "sqrt", sqrt_link$linkfun, sqrt3_link$linkfun)
  linkinv  <- ifelse(link == "sqrt", sqrt_link$linkinv, sqrt3_link$linkinv)
  mu.eta   <- ifelse(link == "sqrt", sqrt_link$mu.eta, sqrt3_link$mu.eta)
  valideta <- ifelse(link == "sqrt", sqrt_link$valideta, function(x) TRUE)
  
  # Gaussian variance is constant = 1
  variance <- function(mu) rep(1, length(mu))
  
  # Deviance residuals for Gaussian: (y - mu)^2
  dev.resids <- function(y, mu, wt) wt * (y - mu)^2
  
  # AIC function for Gaussian from standard definition
  aic <- function(y, n, mu, wt, dev) {
    nobs <- n
    dev/nobs + 2  # simplified; actually would be n*(log(dev/n*2*pi)+1)
  }
  
  # Initialization: ensure positive responses for sqrt link
  initialize <- expression({
    if (any(y < 0)) stop("negative values not allowed with sqrt link")
    mustart <- pmax(y, 0) + 0.1 # a small positive offset
  })
  
  # Validity checks
  validmu <- ifelse(link == "sqrt", function(mu) all(mu > 0), function(mu) TRUE)
  
  # Construct the family object
  structure(
    list(
      family = "gaussian",
      link = "sqrt",
      linkfun = linkfun,
      linkinv = linkinv,
      variance = variance,
      dev.resids = dev.resids,
      aic = aic,
      mu.eta = mu.eta,
      initialize = initialize,
      validmu = validmu,
      valideta = valideta
    ),
    class = "family"
  )
}


