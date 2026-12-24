# ===========================================================================
# CONDITIONAL OCCURRENCE CALIBRATION — TYPE I ERROR + POWER (4 thresholds)
# SCMT at highest t4 vs 4-threshold joint Wald; chi-square vs conditional MC.
# All computations are in R. Plots require ggplot2.
#
# Run:
#   Rscript occurrence_test_six_alternatives.R --quick
#   Rscript occurrence_test_six_alternatives.R --pilot
#   Rscript occurrence_test_six_alternatives.R --full
#   Rscript occurrence_test_six_alternatives.R --full --only-power \
#      --power-n=1000,3000 --R-power=2000 --B=1999
#   Rscript occurrence_test_six_alternatives.R --full --only-null \
#      --R-null=5000 --B=1999
#
# Defaults: quick (Rnull=100, Rpower=100, B=199),
#           pilot (Rnull=500, Rpower=500, B=499),
#           full  (Rnull=5000, Rpower=2000, B=1999).
# Null n-grid: 200,400,800,1500,3000. Power n: 3000 (override as needed).
# R-null = independent datasets PER n; R-power = independent datasets PER
# alternative AND PER power sample size; B = conditional MC replications PER
# dataset. The outer replications, rather than B, control the precision of
# the estimated rejection frequencies.
#
# IMPORTANT: MC type I validity is finite-sample under the exact conditional
# occurrence null and independent forecast-outcome pairs. For the 'Lowest
# only' alternative the t4 null is STILL TRUE: SCMT t4 rejection frequency
# there is a size diagnostic, not power against a false single-threshold null.
# ===========================================================================

setwd("~/Documents/Github/Tail-Calibration-of-Probabilistic-Forecasts")

args <- commandArgs(trailingOnly=TRUE)
get_opt <- function(prefix, default) {
  x <- args[startsWith(args, prefix)]
  if (length(x)) substring(x[1], nchar(prefix)+1L) else default
}
selected <- c('--quick','--pilot','--full')
if (sum(selected %in% args)>1L) stop('Select at most one of --quick, --pilot, --full.')
mode <- if ('--full' %in% args) 'full' else if ('--pilot' %in% args) 'pilot' else 'quick'
defaults <- switch(mode,
                   quick=list(B=199L, Rnull=100L, Rpower=100L),
                   pilot=list(B=499L, Rnull=500L, Rpower=500L),
                   full=list(B=1999L, Rnull=5000L, Rpower=2000L))
B <- as.integer(get_opt('--B=', as.character(defaults$B)))
Rnull <- as.integer(get_opt('--R-null=',as.character(defaults$Rnull)))
Rpower <- as.integer(get_opt('--R-power=',as.character(defaults$Rpower)))
n_grid <- as.integer(strsplit(get_opt('--n-grid=','200,400,800,1500,3000'),',',fixed=TRUE)[[1]])
power_n <- as.integer(strsplit(get_opt('--power-n=','3000'),',',fixed=TRUE)[[1]])
seed <- as.integer(get_opt('--seed=','20261219'))
out <- get_opt('--out=',paste0('scmt_joint_results_six_alternatives_',mode))
only_null <- '--only-null' %in% args
only_power <- '--only-power' %in% args
if (only_null && only_power) stop('Choose only one of --only-null or --only-power.')
run_null <- !only_power
run_power <- !only_null
low_strength <- as.numeric(get_opt('--lowest-strength=','0.55'))
high_strong_strength <- as.numeric(get_opt('--strong-highest-strength=','0.35'))
high_weak_strength <- as.numeric(get_opt('--weak-highest-strength=','0.20'))
opp_low_strength <- as.numeric(get_opt('--opposite-low-strength=','0.18'))
opp_over_strength <- as.numeric(get_opt('--opposite-over-strength=','0.65'))
strong_shift <- as.numeric(get_opt('--strong-shift=','0.45'))
weak_shift <- as.numeric(get_opt('--weak-shift=','0.12'))
stopifnot(B>=1L,Rnull>=1L,Rpower>=1L,all(n_grid>20L),all(power_n>20L),
          !anyNA(c(n_grid,power_n,B,Rnull,Rpower,seed)),
          all(c(low_strength,high_strong_strength,high_weak_strength,opp_low_strength,opp_over_strength)>=0),
          all(c(low_strength,high_strong_strength,high_weak_strength,opp_low_strength,opp_over_strength)<=1),
          high_strong_strength>=high_weak_strength,
          strong_shift>=0,weak_shift>=0)
set.seed(seed)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
alpha <- 0.05
K <- 4L
J <- 4L
thresholds <- c(2.5339534881024663,3.4039218476276223,
                4.5395662590044080,6.3066745450389420)
methods <- c('SCMT_t4_Asymptotic','SCMT_t4_MC',
             'Joint_Wald_Asymptotic','Joint_Wald_MC')
alternatives <- c('Lowest only','Strong highest only','Weak highest only',
                  'Opposite ends','Strong persistent','Weak persistent')
cat('Mode:',mode,'; B:',B,'; Rnull:',Rnull,'; Rpower:',Rpower,
    '; n-grid:',paste(n_grid,collapse=','),
    '; power n:',paste(power_n,collapse=','),'\n')

# ---------------------------------------------------------------------------
# Forecast model: F_theta(t) = plogis((t-mu)/s)^kappa, independent parameters.
# h(theta) = (1,mu/.8,log(s)/.25,log(kappa)/.30), 4 instruments.
# Scaling of the last three instruments does not change Wald statistics.
# ---------------------------------------------------------------------------
draw_theta <- function(n) data.frame(
  mu=rnorm(n,0,0.8), log_s=rnorm(n,0,0.25),
  log_kappa=rnorm(n,0,0.30))
instruments <- function(theta) cbind(
  intercept=rep(1,nrow(theta)), mu=theta$mu/0.8,
  log_s=theta$log_s/0.25, log_kappa=theta$log_kappa/0.30)
forecast_probs <- function(theta) {
  p <- vapply(thresholds,function(t) {
    z <- (t-theta$mu)/exp(theta$log_s)
    -expm1(exp(theta$log_kappa)*log(plogis(z)))
  },numeric(nrow(theta)))
  pmin(pmax(p,1e-14),1-1e-14)
}

# ---------------------------------------------------------------------------
# Alternatives give TRUE conditional probabilities q_k(theta), so the
# simulated D_{ik}=1{Uniform_i<q_ik} are properly nested. Forecast p stays
# unchanged inside the Wald statistics and conditional-null simulations.
# ---------------------------------------------------------------------------
true_probs <- function(p,scenario) {
  q <- p
  gap01 <- 1-p[,1]
  gap12 <- p[,1]-p[,2]
  gap34 <- p[,3]-p[,4]
  if (scenario=='Lowest only') {
    q[,1] <- p[,1]+low_strength*pmin(gap01,gap12)
  } else if (scenario=='Strong highest only') {
    q[,4] <- p[,4]+high_strong_strength*gap34
  } else if (scenario=='Weak highest only') {
    q[,4] <- p[,4]+high_weak_strength*gap34
  } else if (scenario=='Opposite ends') {
    q[,1] <- p[,1]+opp_low_strength*pmin(gap01,gap12)
    q[,4] <- (1-opp_over_strength)*p[,4]
  } else if (scenario=='Strong persistent') {
    q <- plogis(qlogis(p)+strong_shift)
  } else if (scenario=='Weak persistent') {
    q <- plogis(qlogis(p)+weak_shift)
  } else stop('Unknown alternative: ',scenario)
  if (any(!is.finite(q)) || any(q<0) || any(q>1) ||
      any(q[,1]<q[,2]) || any(q[,2]<q[,3]) || any(q[,3]<q[,4]))
    stop('Invalid nesting under alternative ',scenario)
  q
}

# ---------------------------------------------------------------------------
# Wald covariance V, with each JK block V_{jk} =
# sum_i [p_i,max(j,k) - p_ij*p_ik] h_i*h_i^T .
# This is a FORECAST-IMPLIED covariance, not a sample covariance of residuals.
# It is fixed when conditioning on the forecasts.
# ---------------------------------------------------------------------------
make_V <- function(H,p) {
  V <- matrix(0,J*K,J*K)
  for (j in seq_len(K)) for (k in seq_len(K)) {
    ij <- (j-1L)*J+seq_len(J)
    ik <- (k-1L)*J+seq_len(J)
    w <- p[,max(j,k)]-p[,j]*p[,k]
    V[ij,ik] <- crossprod(H,H*w)
  }
  (V+t(V))/2
}
safe_chol <- function(V) tryCatch(chol(V), error=function(e) NULL)
quadratic_rows <- function(U,R) {
  if (is.null(R)) return(rep(0,nrow(U)))
  # V = t(R)%*%R; U_i' V^{-1} U_i = || solve(t(R),U_i) ||^2
  Z <- forwardsolve(t(R),t(U))
  pmax(0,colSums(Z*Z))
}
stat_pair <- function(U,R4,Rjoint) {
  if (is.null(dim(U))) U <- matrix(U,nrow=1L)
  top <- (K-1L)*J+seq_len(J)
  cbind(SCMT_t4=quadratic_rows(U[,top,drop=FALSE],R4),
        Joint_Wald=quadratic_rows(U,Rjoint))
}

# U = stacked moment sums with blocks corresponding to t1,...,t4.
observed_moments <- function(H,p,q,u) {
  n <- nrow(H)
  D <- matrix(u,nrow=n,ncol=K)<q
  unlist(lapply(seq_len(K),function(k)
    colSums(H*(as.numeric(D[,k])-p[,k]))),use.names=FALSE)
}

# One uniform per observation/replication, used across ALL thresholds.
# Chunking keeps B*n memory bounded even if B is large.
null_moments <- function(H,p,B,chunk=500L) {
  n <- nrow(H)
  result <- matrix(0,B,J*K)
  starts <- seq.int(1L,B,by=chunk)
  for (first in starts) {
    last <- min(B,first+chunk-1L)
    bb <- last-first+1L
    W <- matrix(runif(bb*n),nrow=bb,ncol=n)
    for (k in seq_len(K)) {
      pk <- p[,k]
      D <- W < matrix(rep(pk,each=bb),nrow=bb,ncol=n)
      cols <- (k-1L)*J+seq_len(J)
      result[first:last,cols] <- sweep((D*1)%*%H,2,colSums(H*pk),'-')
    }
  }
  result
}

# Four methods from the same TWO observed statistics: reference only differs.
p_values <- function(Uobs,Usim,R4,Rjoint,B) {
  obs <- as.numeric(stat_pair(Uobs,R4,Rjoint)[1,])
  sim <- stat_pair(Usim,R4,Rjoint)
  p_mc <- (1+colSums(sweep(sim,2,obs,FUN=`>=`)))/(B+1)
  p_as <- c(pchisq(obs[1],df=J,lower.tail=FALSE),
            pchisq(obs[2],df=J*K,lower.tail=FALSE))
  setNames(c(p_as[1],p_mc[1],p_as[2],p_mc[2]),methods)
}

# Wilson 95% confidence intervals for OUTER rejection-frequency uncertainty.
wilson <- function(successes,trials,confidence=0.95) {
  z <- qnorm((1+confidence)/2)
  phat <- successes/trials
  den <- 1+z*z/trials
  mid <- (phat+z*z/(2*trials))/den
  half <- z*sqrt(phat*(1-phat)/trials+z*z/(4*trials^2))/den
  c(lower=pmax(0,mid-half),upper=pmin(1,mid+half))
}
result_summary <- function(mat,n,label,scenario=NA_character_) {
  # mat is replications x methods, values are p-values
  rejected <- mat<=alpha
  counts <- colSums(rejected)
  intervals <- t(vapply(seq_along(methods),function(j)
    wilson(counts[j],nrow(mat)),numeric(2)))
  data.frame(n=n,scenario=scenario,method=methods,
             rejections=unname(counts),replications=nrow(mat),
             rate=unname(counts/nrow(mat)),lower=intervals[,1],
             upper=intervals[,2],B=B,experiment=label,
             row.names=NULL)
}
raw_rows <- function(pvals,n,scenario) {
  data.frame(n=n,rep=rep(seq_len(nrow(pvals)),each=length(methods)),
             scenario=scenario,
             method=rep(methods,times=nrow(pvals)),
             p_value=as.numeric(t(pvals)),
             reject=as.integer(as.numeric(t(pvals))<=alpha))
}

# ---------------------------------------------------------------------------
# Experiment A: null rejection rates versus n.
# ---------------------------------------------------------------------------
if (run_null) {
  cat('\nRunning Type I error simulations...\n')
  summary_list <- vector('list',length(n_grid))
  raw_list <- vector('list',length(n_grid))
  for (a in seq_along(n_grid)) {
    n <- n_grid[a]
    pvmat <- matrix(NA_real_,Rnull,length(methods),dimnames=list(NULL,methods))
    singular4 <- 0L;singular_joint <- 0L
    for (rr in seq_len(Rnull)) {
      theta <- draw_theta(n); H <- instruments(theta); p <- forecast_probs(theta)
      V <- make_V(H,p); top <- (K-1L)*J+seq_len(J)
      R4 <- safe_chol(V[top,top,drop=FALSE]);Rj <- safe_chol(V)
      singular4 <- singular4+as.integer(is.null(R4))
      singular_joint <- singular_joint+as.integer(is.null(Rj))
      Uobs <- observed_moments(H,p,p,runif(n))
      Usim <- null_moments(H,p,B)
      pvmat[rr,] <- p_values(Uobs,Usim,R4,Rj,B)
    }
    summary_list[[a]] <- result_summary(pvmat,n,'Type I')
    summary_list[[a]]$singular_SCMT <- singular4
    summary_list[[a]]$singular_joint <- singular_joint
    raw_list[[a]] <- raw_rows(pvmat,n,'Exact null')
    cat('n=',n,' | R=',Rnull,' | reject %:',
        paste(sprintf('%.2f',100*colMeans(pvmat<=alpha)),collapse=', '),
        ' | singular:',singular4,'/',singular_joint,'\n')
  }
  null_summary <- do.call(rbind,summary_list)
  null_raw <- do.call(rbind,raw_list)
  write.csv(null_summary,file.path(out,'type1_error_summary.csv'),row.names=FALSE)
  write.csv(null_raw,file.path(out,'type1_error_replicates.csv'),row.names=FALSE)
}

# ---------------------------------------------------------------------------
# Experiment B: power/rejection rates under six fixed alternatives.
# Reuse same forecast array, simulated null moments, and u_obs across scenarios
# in each outer replicate. This makes comparison of alternatives paired.
# ---------------------------------------------------------------------------
if (run_power) {
  cat('\nRunning power simulations...\n')
  summary_list <- list();raw_list <- list();entry <- 0L
  for (n in power_n) {
    pv_by_scenario <- lapply(alternatives, function(x) {
      matrix(NA_real_, nrow=Rpower, ncol=length(methods),
             dimnames=list(NULL,methods))
    })
    names(pv_by_scenario) <- alternatives
    for (rr in seq_len(Rpower)) {
      theta <- draw_theta(n); H <- instruments(theta);p <- forecast_probs(theta)
      V <- make_V(H,p);top <- (K-1L)*J+seq_len(J)
      R4 <- safe_chol(V[top,top,drop=FALSE]);Rj <- safe_chol(V)
      Usim <- null_moments(H,p,B)
      u_obs <- runif(n)
      for (scenario in alternatives) {
        q <- true_probs(p,scenario)
        Uobs <- observed_moments(H,p,q,u_obs)
        pv_by_scenario[[scenario]][rr,] <- p_values(Uobs,Usim,R4,Rj,B)
      }
    }
    for (scenario in alternatives) {
      entry <- entry+1L
      mat <- pv_by_scenario[[scenario]]
      summary_list[[entry]] <- result_summary(mat,n,'Power',scenario)
      raw_list[[entry]] <- raw_rows(mat,n,scenario)
      cat('n=',n,' | ',scenario,' | rejection %:',
          paste(sprintf('%.2f',100*colMeans(mat<=alpha)),collapse=', '),'\n',sep='')
    }
  }
  power_summary <- do.call(rbind,summary_list)
  power_raw <- do.call(rbind,raw_list)
  write.csv(power_summary,file.path(out,'power_summary.csv'),row.names=FALSE)
  write.csv(power_raw,file.path(out,'power_replicates.csv'),row.names=FALSE)
  
  # Approximate marginal occurrence-error profiles for plot interpretation.
  # Separate forecasts so these do not affect estimates in the power study.
  theta_profile <- draw_theta(100000L)
  p_profile <- forecast_probs(theta_profile)
  profiles <- do.call(rbind,lapply(alternatives,function(scenario) {
    q_profile <- true_probs(p_profile,scenario)
    data.frame(scenario=scenario,threshold=paste0('t',seq_len(K)),
               forecast=colMeans(p_profile),true=colMeans(q_profile),
               difference=colMeans(q_profile-p_profile))
  }))
  write.csv(profiles,file.path(out,'alternative_profiles.csv'),row.names=FALSE)
  write.csv(data.frame(threshold=paste0('t',seq_len(K)),value=thresholds,
                       mean_forecast_exceedance=colMeans(p_profile)),
            file.path(out,'thresholds.csv'),row.names=FALSE)
}

# ---------------------------------------------------------------------------
# Publication-ready plots, with separate uncertainty intervals and labels.
# ---------------------------------------------------------------------------
if (!requireNamespace('ggplot2',quietly=TRUE)) {
  message('ggplot2 not available; CSVs saved. Install using install.packages("ggplot2").')
} else {
  library(ggplot2)
  colors <- c('Asymptotic'='#C96644','Conditional MC'='#087E86')
  theme_study <- theme_minimal(base_size=12)+
    theme(plot.title=element_text(size=16,face='bold',color='#182E42'),
          plot.subtitle=element_text(size=10,color='#475569'),
          strip.text=element_text(face='bold',size=11),
          panel.grid.minor=element_blank(),
          legend.position='bottom',
          plot.background=element_rect(fill='white',color=NA),
          panel.background=element_rect(fill='white',color=NA))
  decorate <- function(x) {
    x$test <- ifelse(startsWith(x$method,'SCMT'),
                     'Single highest threshold (t4)','Joint Wald (4 thresholds)')
    x$calibration <- factor(ifelse(endsWith(x$method,'_MC'),
                                   'Conditional MC','Asymptotic'),levels=names(colors))
    x
  }
  if (run_null) {
    x <- decorate(null_summary)
    fig <- ggplot(x,aes(x=n,y=rate,color=calibration,group=calibration))+
      geom_hline(yintercept=alpha,linetype='dashed',color='#64748B',linewidth=.8)+
      geom_errorbar(aes(ymin=lower,ymax=upper),width=30,linewidth=.65)+
      geom_line(linewidth=1.1)+geom_point(size=2.8)+
      facet_wrap(~test,nrow=1)+scale_color_manual(values=colors)+
      scale_x_continuous(breaks=n_grid,labels=function(v)format(v,big.mark=','))+
      scale_y_continuous(labels=function(v)sprintf('%.0f%%',100*v),limits=c(0,NA))+
      labs(title='Type I error versus sample size',
           subtitle=sprintf('Nominal 5%% | %s independent null datasets per n | B=%s | Wilson 95%% intervals',
                            format(Rnull,big.mark=','),format(B,big.mark=',')),
           x='Sample size n',y='Empirical rejection probability',color=NULL)+theme_study
    ggsave(file.path(out,'01_type1_error_vs_n.png'),fig,
           width=13,height=5.7,dpi=220,bg='white')
  }
  if (run_power) {
    x <- decorate(power_summary)
    x$scenario <- factor(x$scenario,levels=alternatives)
    x$n_label <- factor(paste0('n = ',format(x$n,big.mark=',')),
                        levels=paste0('n = ',format(power_n,big.mark=',')))
    fig <- ggplot(x,aes(x=scenario,y=rate,fill=calibration))+
      geom_col(position=position_dodge(width=.78),width=.70)+
      geom_errorbar(aes(ymin=lower,ymax=upper),
                    position=position_dodge(width=.78),width=.2,linewidth=.55)+
      facet_grid(n_label~test)+scale_fill_manual(values=colors)+
      scale_y_continuous(labels=function(v)sprintf('%.0f%%',100*v),
                         limits=c(0,1),expand=expansion(mult=c(0,0.025)))+
      labs(title='Power and rejection rates under occurrence miscalibration',
           subtitle=paste0(length(alternatives),' alternatives | B=',format(B,big.mark=','),
                           ' conditional null draws | R=',format(Rpower,big.mark=','),
                           ' outer datasets per scenario | Wilson 95% intervals'),
           x=NULL,y='Rejection frequency',fill=NULL)+
      theme_study+theme(axis.text.x=element_text(angle=30,hjust=1))
    ggsave(file.path(out,'02_power_grouped_bars.png'),fig,
           width=15,height=ifelse(length(power_n)>1,9.1,6.3),dpi=220,bg='white')
    
    # One tile per test/calibration; facilitates compact comparison.
    x$method_short <- factor(x$method,levels=methods,
                             labels=c('SCMT asym.','SCMT MC','Joint asym.','Joint MC'))
    fig <- ggplot(x,aes(x=method_short,y=scenario,fill=rate))+
      geom_tile(color='white',linewidth=1.4)+
      geom_text(aes(label=sprintf('%.1f%%',100*rate)),size=3.8)+
      facet_wrap(~n_label,ncol=1)+
      scale_fill_gradient(low='#F2F8F8',high='#197E87',limits=c(0,1))+
      labs(title='Rejection-frequency heatmap',
           subtitle='Lowest-only: SCMT t4 null remains true (its rejection rate is size, not power)',
           x=NULL,y=NULL,fill='Rejection')+
      theme_study+theme(panel.grid=element_blank())
    ggsave(file.path(out,'03_power_heatmap.png'),fig,
           width=10.7,height=ifelse(length(power_n)>1,10,6.3),dpi=220,bg='white')
    
    xprof <- profiles
    xprof$scenario <- factor(xprof$scenario,levels=alternatives)
    xprof$threshold <- factor(xprof$threshold,levels=paste0('t',1:K))
    fig <- ggplot(xprof,aes(x=threshold,y=100*difference,group=1))+
      geom_hline(yintercept=0,color='#64748B',linewidth=.6)+
      geom_segment(aes(xend=threshold,y=0,yend=100*difference),
                   linewidth=1.3,color='#087E86')+
      geom_point(size=3,color='#C96644')+
      facet_wrap(~scenario,ncol=3,scales='free_y')+
      labs(title='True minus forecast occurrence probabilities',
           subtitle='Positive = underprediction; negative = overprediction. Units: percentage points.',
           x='Threshold',y='Occurrence error (percentage points)')+theme_study
    ggsave(file.path(out,'04_scenario_profiles.png'),fig,
           width=12.5,height=7.4,dpi=220,bg='white')
  }
}

cat('\nFinished. Output directory:',normalizePath(out),'\n')
