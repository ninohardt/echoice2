#include "RcppArmadillo.h"
#include "myomp.h"
#include "engine_mcmc.h"

using namespace arma;
using namespace Rcpp;

// [[Rcpp::depends(RcppArmadillo)]]



// notes
// it is possible to use unordered_map to consolidate code
// but there would also be downsides

//global timing objects
time_t itime2;


void startTimer() {
  itime2 = time(NULL);
  // Rcout << " Computation in progress \n";
  //REprintf("Computation in progress \n");
}

void infoTimer(int rep, int R) {
  time_t ctime = time(NULL);    
  
  //time to end
  double timetoend = difftime(ctime, itime2) / 60.0 * (R - rep - 1) / (rep+1);
  
  //percent done, typecast
  double perc1=(double)rep/(double)R;
  
  //round percent done
  int perc = floor(perc1*100+0.5);
  
  //overwrite output with current status
  if(timetoend>0.5){
    REprintf("\r");
    REprintf("Computing (%i percent), ETA: %.2f min.", perc, timetoend);
  }
}



// constants
static double const log2pi = std::log(2.0 * M_PI);


 // [[Rcpp::export]]
 vec revd(int    n=100, 
          double loc=0, 
          double scale=1){
   return(loc-scale*log(-log(runif(n))));
 }


// [[Rcpp::export]]
vec revdx(vec locs, 
          vec scales){
  
  int n = locs.n_elem;
  vec out(n);
  out = locs-scales%log(-log(randu(n)));
  
  return(out);
}


 // [[Rcpp::export]]
 vec revd0(int n, double scale){
   
   vec out(n);
   out = -scale*log(-log(randu(n) ));
   
   return(out);
 }

//multinomial draw (~rmultinom(1,1,probs))
vec rmuno(vec const& probs){
  int n = probs.n_elem;
  vec out(n);
  out.fill(0);
  
  int k = sum(as_scalar(randu(1))>cumsum(probs));
  if(k<n){
    out(k)=1;
  }
  return(out);
}

//multinomial draw - index
int rmuno2(vec const& probs){
  int k = sum(as_scalar(randu(1))>cumsum(probs));
  return(k);
}



 // [[Rcpp::export]]
 mat riwish(double v, mat S){
   return(iwishrnd( S, v ));
 }



//crossprod functions for more readable code
mat crprod(arma::mat const& m1){
  return(arma::trans(m1)*m1);
}

mat tcrprod(arma::mat const& m1){
  return(m1*arma::trans(m1));
}


//normal density (L is upper triangular Cholesky factor: L' * L = SIGMA)
// [[Rcpp::export]]
double lndMvnc(arma::vec const& x, 
               arma::vec const& mu, 
               arma::mat const& L){
  
  arma::mat rooti = arma::inv(trimatu(L));
  vec z = trans(rooti) * (x - mu);
  
  return -(x.n_elem / 2.0) * log2pi - 0.5 * arma::dot(z, z) + arma::accu(arma::log(rooti.diag()));
}



 // [[Rcpp::export]]
 mat rmvn(int n, vec mu, mat sig){
   return(trans(mvnrnd(mu, sig, n)));
 }









///////////////////////////////////////////////
// DD compensatory
///////////////////////////////////////////////


//log-likelihood

 // [[Rcpp::export]]
 double ddl(arma::vec const& theta, 
            arma::uvec const& nalts,
            arma::vec const& X, 
            arma::vec const& P, 
            arma::mat const& A, 
            int ntask, 
            int p ){
   
   //para
   arma::vec beta = theta(arma::span(0,p-2));
   double beta_p  = exp(theta(p-1));
   
   //init ll
   double ll=0;
   int xpicker = 0;
   
   //task level
   for(int tt=0; tt<ntask; tt++){
     int nalt = nalts(tt);
     double denom=1;
     double aby=0;
     
     //alternative level
     for(int kk=0; kk<nalt; kk++){
       
       double x = X(xpicker);
       double p = P(xpicker);
       double ab = as_scalar(A.row(xpicker)*beta);
       
       ab+= (-beta_p*p);
       denom+=exp(ab);
       
       if(x>0){
         aby+=ab;
       }
       
       xpicker+=1; //move up index for X,A,P
     }
     
     //add to LL
     ll+=(aby-log(denom));
     
   }
   return(ll);
 }



vec ddLL(mat const&Theta,
         vec const& XX, 
         vec const& PP,
         mat const& AA,
         uvec const& nalts,
         ivec const& ntasks,  
         ivec const& xfr,  
         ivec const& xto,  
         ivec const& lfr,  
         ivec const& lto,
         int p, int N, int cores=1){
  
  ec_fast::RespDataset ds;
  ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N);
  vec ll_olds(N);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
  for(int n=0; n<N; n++){
    ll_olds(n) = ec_fast::ddl_fast(Theta.colptr(n), ds.resp[n], p);
  }
  return(ll_olds);
}



 // [[Rcpp::export]]
 mat ddLLs(cube const&THETAS,
           vec const& XX, 
           vec const& PP,
           mat const& AA,
           uvec const& nalts,
           ivec const& ntasks,  
           ivec const& xfr,  
           ivec const& xto,  
           ivec const& lfr,  
           ivec const& lto,
           int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N);
   int R = THETAS.n_slices;
   mat ll_olds(N, R);
   
   for(int r=0; r<R; r++){
     Rcpp::checkUserInterrupt();
     mat const& Th = THETAS.slice(r);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
     for(int n=0; n<N; n++){
       ll_olds(n, r) = ec_fast::ddl_fast(Th.colptr(n), ds.resp[n], p);
     }
   }
   
   return(ll_olds);
 }




//generate one draw 

//i-level draws RWMH


// entire loop


// [[Rcpp::export]]
List loop_dd_RWMH(vec const& XX,
                  vec const& PP,
                  mat const& AA,
                  uvec const& nalts,
                  ivec const& ntasks,
                  ivec const& xfr,
                  ivec const& xto,
                  ivec const& lfr,
                  ivec const& lto,
                  int p, int N,
                  int R, int keep,
                  mat const& Bbar, mat const& A, double nu, mat const& V,
                  int tuneinterval = 30, double steptunestart = 0.5, int tunelength = 10000, int tunestart = 500,
                  int progressinterval = 100, int cores = 1,
                  std::string sampler = "rwmh") {
  return ec_fast::run_dd_mcmc<false, false>(
    XX, PP, AA, nullptr, nullptr, nalts, ntasks, xfr, xto, lfr, lto,
    p, N, R, keep, Bbar, A, nu, V,
    tuneinterval, steptunestart, tunelength, tunestart,
    progressinterval, cores, ec_fast::parse_sampler(sampler));
}




///////////////////////////////////////////////
// Discrete Demand with conjunctive screening rules
///////////////////////////////////////////////

//update screening prior (sequential: R's RNG is not thread-safe and K is small)
//log-likelihood


 // [[Rcpp::export]]
 double ddlsr(arma::vec const& theta, 
              arma::ivec const& taui,
              arma::uvec const& nalts,
              arma::vec const& X, 
              arma::vec const& P, 
              arma::mat const& A, 
              arma::mat const& Afull, 
              int ntask, 
              int p ){
   
   //para
   arma::vec beta = theta(arma::span(0,p-2));
   double beta_p  = exp(theta(p-1));
   
   //init ll
   double ll=0;
   int xpicker = 0;
   
   //task level
   for(int tt=0; tt<ntask; tt++){
     int nalt = nalts(tt);
     double denom=1;
     double aby=0;
     
     //alternative level
     for(int kk=0; kk<nalt; kk++){
       
       double x = X(xpicker);
       double p = P(xpicker);
       double ab = as_scalar(A.row(xpicker)*beta);
       ab+=(-beta_p*p);
       
       //screening
       if(as_scalar(Afull.row(xpicker)*taui)>(0.01)){
         
       }else{
         denom+=exp(ab);
       }
       
       //chosen product
       if(x>0){
         aby+=ab;
       }
       
       xpicker+=1; //move up index for X,A,P
     }
     
     //add to LL
     ll+=(aby-log(denom));
   }
   return(ll);
 }



//update 'betas' of DD model with conjunctive screening



//update screening for all individuals




//entire loop of DD conjunctive screening model

// [[Rcpp::export]]
List loop_ddrs_RWMH(vec const& XX,
                    vec const& PP,
                    mat const& AA,
                    mat const& AAf,
                    imat const& tauconst,
                    uvec const& nalts,
                    ivec const& ntasks,
                    ivec const& xfr,
                    ivec const& xto,
                    ivec const& lfr,
                    ivec const& lto,
                    int p, int N,
                    int R, int keep,
                    mat const& Bbar, mat const& A, double nu, mat const& V,
                    int tuneinterval = 30, double steptunestart = 0.5, int tunelength = 10000, int tunestart = 500,
                    int progressinterval = 100, int cores = 1,
                    std::string sampler = "rwmh") {
  return ec_fast::run_dd_mcmc<true, false>(
    XX, PP, AA, &AAf, &tauconst, nalts, ntasks, xfr, xto, lfr, lto,
    p, N, R, keep, Bbar, A, nu, V,
    tuneinterval, steptunestart, tunelength, tunestart,
    progressinterval, cores, ec_fast::parse_sampler(sampler));
}




//Log-Likelihood for several respondents and draws for DD conjunctive screening model
vec ddsrLL(mat const& Theta,
           imat const& tauis,
           vec const& XX, 
           vec const& PP,
           mat const& AA,
           mat const& AAf,
           uvec const& nalts,
           ivec const& ntasks,  
           ivec const& xfr,  
           ivec const& xto,  
           ivec const& lfr,  
           ivec const& lto,
           int p, int N, int cores=1){
  

  vec ll_olds(N);
#pragma omp parallel for schedule(static) num_threads(cores)
  for(int n=0; n<N; n++){
    ll_olds(n)= 
      ddlsr(Theta.col(n),
            tauis.col(n),
            nalts(span(lfr(n),lto(n))),
            XX(span(xfr(n),xto(n))), 
            PP(span(xfr(n),xto(n))), 
            AA(span(xfr(n),xto(n)),span::all),
            AAf(span(xfr(n),xto(n)),span::all), 
            ntasks(n), p);
  }
  
  return(ll_olds);
}



 // [[Rcpp::export]]
 mat ddsrLLs(cube const&THETAS,
             icube const&TAUIS,
             vec const& XX, 
             vec const& PP,
             mat const& AA,
             mat const& AAf,
             uvec const& nalts,
             ivec const& ntasks,  
             ivec const& xfr,  
             ivec const& xto,  
             ivec const& lfr,  
             ivec const& lto,
             int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, nullptr, &AAf, false);
   int R = THETAS.n_slices;
   mat ll_olds(N, R);
   
   for(int r=0; r<R; r++){
     Rcpp::checkUserInterrupt();
     mat const& Th = THETAS.slice(r);
     imat const& Ta = TAUIS.slice(r);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
     for(int n=0; n<N; n++){
       ll_olds(n, r) = ec_fast::ddlsr_fast(Th.colptr(n), Ta.colptr(n), ds.resp[n], p);
     }
   }
   
   return(ll_olds);
 }





///////////////////////////////////////////////
// Discrete Demand - Screening w/price
///////////////////////////////////////////////



 // [[Rcpp::export]]
 double ddlsrpr(arma::vec const& theta, 
                arma::ivec const& taui,
                double tau_pr,
                arma::uvec const& nalts,
                arma::vec const& X, 
                arma::vec const& P, 
                arma::mat const& A, 
                arma::mat const& Afull, 
                int ntask, 
                int p ){
   
   //para
   arma::vec beta = theta(arma::span(0,p-2));
   double beta_p  = exp(theta(p-1));
   
   //init ll
   double ll=0;
   int xpicker = 0;
   
   //task level
   for(int tt=0; tt<ntask; tt++){
     int nalt = nalts(tt);
     double denom=1;
     double aby=0;
     
     //alternative level
     for(int kk=0; kk<nalt; kk++){
       
       double x = X(xpicker);
       double p = P(xpicker);
       double ab = as_scalar(A.row(xpicker)*beta);
       ab+=(-beta_p*p);
       
       //screening
       if(as_scalar(Afull.row(xpicker)*taui)>(0.01)){
         
       }else{
         if(p<=exp(tau_pr)){
           denom+=exp(ab);
         }
       }
       
       //chosen product
       if(x>0){
         aby+=ab;
       }
       
       xpicker+=1; //move up index for X,A,P
     }
     
     //add to LL
     ll+=(aby-log(denom));
   }
   return(ll);
 }

 
 //Log-Likelihood for several respondents and draws for DD conjunctive screening model
 vec ddsrprLL(mat const& Theta,
            imat const& tauis,
            vec const& tau_prs,
            vec const& XX, 
            vec const& PP,
            mat const& AA,
            mat const& AAf,
            uvec const& nalts,
            ivec const& ntasks,  
            ivec const& xfr,  
            ivec const& xto,  
            ivec const& lfr,  
            ivec const& lto,
            int p, int N, int cores=1){
   

   vec ll_olds(N);
#pragma omp parallel for schedule(static) num_threads(cores)
   for(int n=0; n<N; n++){
     ll_olds(n)= 
       ddlsrpr(Theta.col(n),
             tauis.col(n),
             tau_prs(n),
             nalts(span(lfr(n),lto(n))),
             XX(span(xfr(n),xto(n))), 
             PP(span(xfr(n),xto(n))), 
             AA(span(xfr(n),xto(n)),span::all),
             AAf(span(xfr(n),xto(n)),span::all), 
             ntasks(n), p);
   }
   
   return(ll_olds);
 }
 
 

 // [[Rcpp::export]]
 mat ddsrprLLs(cube const&THETAS,
             icube const&TAUIS,
             mat const&TAU_PR,
             vec const& XX, 
             vec const& PP,
             mat const& AA,
             mat const& AAf,
             uvec const& nalts,
             ivec const& ntasks,  
             ivec const& xfr,  
             ivec const& xto,  
             ivec const& lfr,  
             ivec const& lto,
             int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, nullptr, &AAf, false);
   int R = THETAS.n_slices;
   mat ll_olds(N, R);
   
   for(int r=0; r<R; r++){
     Rcpp::checkUserInterrupt();
     mat const& Th = THETAS.slice(r);
     imat const& Ta = TAUIS.slice(r);
     double const* tp = TAU_PR.colptr(r);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
     for(int n=0; n<N; n++){
       ll_olds(n, r) = ec_fast::ddlsrpr_fast(Th.colptr(n), Ta.colptr(n), tp[n], ds.resp[n], p);
     }
   }
   
   return(ll_olds);
 }
 











// [[Rcpp::export]]
List loop_ddrspr_RWMH(vec const& XX,
                      vec const& PP,
                      mat const& AA,
                      mat const& AAf,
                      imat const& tauconst,
                      uvec const& nalts,
                      ivec const& ntasks,
                      ivec const& xfr,
                      ivec const& xto,
                      ivec const& lfr,
                      ivec const& lto,
                      int p, int N,
                      int R, int keep,
                      mat const& Bbar, mat const& A, double nu, mat const& V,
                      int tuneinterval = 30, double steptunestart = 0.5, int tunelength = 10000, int tunestart = 500,
                      int progressinterval = 100, int cores = 1,
                      std::string sampler = "rwmh") {
  return ec_fast::run_dd_mcmc<true, true>(
    XX, PP, AA, &AAf, &tauconst, nalts, ntasks, xfr, xto, lfr, lto,
    p, N, R, keep, Bbar, A, nu, V,
    tuneinterval, steptunestart, tunelength, tunestart,
    progressinterval, cores, ec_fast::parse_sampler(sampler));
}








///////////////////////////////////////////////
// DD Demand
///////////////////////////////////////////////



 //[[Rcpp::export]]
 arma::field<arma::vec> dddem(vec const& PP,
                              mat const& AA,
                              uvec const& nalts,
                              uvec const& tlens,
                              ivec const& ntasks,  
                              ivec const& xfr,
                              ivec const& xto,  
                              ivec const& lfr,  
                              ivec const& lto,
                              cube const& thetaDraw,
                              int cores=1,
                              bool verbose=true){
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   auto rngs = ec_fast::make_indexed_rngs(R);
   [[maybe_unused]] const int nthreads = std::max(1, cores);
   
   //start timer
   if(verbose){
    startTimer();
   }
   
   //resp-level
   for(int n=0; n<N; n++){
     if(verbose){
       infoTimer(n,N);
      }
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs = PP(span(xpick,xpick+nalt-1));
       arma::mat Atask = AA(span(xpick,xpick+nalt-1),span::all);
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(nthreads)
       for (int ir = 0; ir <R; ++ir){
         auto& rng = rngs[ir];
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-2));
         double beta_p = exp(theta(p-1));
         
         arma::vec ab = Atask*beta - prcs*beta_p;
         arma::vec eab = exp(ab);
         arma::vec pr = eab/(1.0+sum(eab));
         int ch = rng.rmuno2(pr);
         
         //if not outside good, choose inside good
         if(ch<nalt){
           demcontainer(ch,ir)=1;
         }
         
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }   
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }





 //[[Rcpp::export]]
 arma::field<arma::vec> ddsrdem(vec const& PP,
                                mat const& AA,
                                mat const& AAf,
                                uvec const& nalts,
                                uvec const& tlens,
                                ivec const& ntasks,  
                                ivec const& xfr,
                                ivec const& xto,  
                                ivec const& lfr,  
                                ivec const& lto,
                                cube const& thetaDraw,
                                cube const& tauDraw, 
                                int cores=1){
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   auto rngs = ec_fast::make_indexed_rngs(R);
   [[maybe_unused]] const int nthreads = std::max(1, cores);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs = PP(span(xpick,xpick+nalt-1));
       arma::mat Atask = AA(span(xpick,xpick+nalt-1),span::all);
       arma::mat Aftask = AAf(span(xpick,xpick+nalt-1),span::all);
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(nthreads)
       for (int ir = 0; ir <R; ++ir){
         auto& rng = rngs[ir];
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-2));
         double beta_p = exp(theta(p-1));
         arma::vec ab = Atask*beta - prcs*beta_p;
         arma::vec eab = exp(ab);
         arma::vec pr = eab/(1.0+sum(eab));
         
         arma::vec taui  = tauDraw.slice(ir).col(n);
         pr.elem(find((Aftask*taui)>0.01))*=0;
         
         //multinomial draw
         int pick_draw = rng.rmuno2(pr);
         
         //if not outside good, choose inside good
         if(pick_draw!=nalt){
           demcontainer(pick_draw,ir)=1;
         }
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }   
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }



 //[[Rcpp::export]]
 arma::field<arma::vec> ddsrprdem(vec const& PP,
                                  mat const& AA,
                                  mat const& AAf,
                                  uvec const& nalts,
                                  uvec const& tlens,
                                  ivec const& ntasks,  
                                  ivec const& xfr,
                                  ivec const& xto,  
                                  ivec const& lfr,  
                                  ivec const& lto,
                                  cube const& thetaDraw,
                                  cube const& tauDraw, 
                                  mat const& tau_pr_Draw,
                                  int cores=1){
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   auto rngs = ec_fast::make_indexed_rngs(R);
   [[maybe_unused]] const int nthreads = std::max(1, cores);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs = PP(span(xpick,xpick+nalt-1));
       arma::mat Atask = AA(span(xpick,xpick+nalt-1),span::all);
       arma::mat Aftask = AAf(span(xpick,xpick+nalt-1),span::all);
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(nthreads)
       for (int ir = 0; ir <R; ++ir){
         auto& rng = rngs[ir];
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-2));
         double beta_p = exp(theta(p-1));
         arma::vec ab = Atask*beta - prcs*beta_p;
         arma::vec eab = exp(ab);
         arma::vec pr = eab/(1.0+sum(eab));
         
         arma::vec taui  = tauDraw.slice(ir).col(n);
         pr.elem(find((Aftask*taui)>0.01))*=0;
         pr.elem(find((prcs>exp(  tau_pr_Draw(n,ir)  ))))*=0;
         
         //multinomial draw
         int pick_draw = rng.rmuno2(pr);
         
         //if not outside good, choose inside good
         if(pick_draw!=nalt){
           demcontainer(pick_draw,ir)=1;
         }
         
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       } 
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }


///////////////////////////////////////////////
// DD Demand-Prob
///////////////////////////////////////////////



 //[[Rcpp::export]]
 arma::field<arma::vec> ddprob(vec const& PP,
                               mat const& AA,
                               uvec const& nalts,
                               uvec const& tlens,
                               ivec const& ntasks,  
                               ivec const& xfr,
                               ivec const& xto,  
                               ivec const& lfr,  
                               ivec const& lto,
                               cube const& thetaDraw,
                               int cores=1){
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs = PP(span(xpick,xpick+nalt-1));
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(cores)
       for (int ir = 0; ir <R; ++ir){
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-2));
         double beta_p = exp(theta(p-1));
         
         arma::vec ab = AA(span(xpick,xpick+nalt-1),span::all)*beta - prcs*beta_p;
         arma::vec pr = exp(ab)/(1+sum(exp(ab)));
         
         demcontainer.col(ir)=pr;
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }   
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }





 //[[Rcpp::export]]
 arma::field<arma::vec> ddsrprob(vec const& PP,
                                 mat const& AA,
                                 mat const& AAf,
                                 uvec const& nalts,
                                 uvec const& tlens,
                                 ivec const& ntasks,  
                                 ivec const& xfr,
                                 ivec const& xto,  
                                 ivec const& lfr,  
                                 ivec const& lto,
                                 cube const& thetaDraw,
                                 cube const& tauDraw, 
                                 int cores=1){
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs = PP(span(xpick,xpick+nalt-1));
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(cores)
       for (int ir = 0; ir <R; ++ir){
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-2));
         double beta_p = exp(theta(p-1));
         arma::vec ab = AA(span(xpick,xpick+nalt-1),span::all)*beta - prcs*beta_p;
         arma::vec pr = exp(ab)/(1+sum(exp(ab)));
         
         arma::vec taui  = tauDraw.slice(ir).col(n);
         pr.elem(find((AAf(span(xpick,xpick+nalt-1),span::all)*taui)>0.01))*=0;
         
         demcontainer.col(ir)=pr;
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }
       
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }



 //[[Rcpp::export]]
 arma::field<arma::vec> ddsrprprob(vec const& PP,
                                   mat const& AA,
                                   mat const& AAf,
                                   uvec const& nalts,
                                   uvec const& tlens,
                                   ivec const& ntasks,  
                                   ivec const& xfr,
                                   ivec const& xto,  
                                   ivec const& lfr,  
                                   ivec const& lto,
                                   cube const& thetaDraw,
                                   cube const& tauDraw, 
                                   mat const& tau_pr_Draw,
                                   int cores=1){
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs = PP(span(xpick,xpick+nalt-1));
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(cores)
       for (int ir = 0; ir <R; ++ir){
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-2));
         double beta_p = exp(theta(p-1));
         arma::vec ab = AA(span(xpick,xpick+nalt-1),span::all)*beta - prcs*beta_p;
         arma::vec pr = exp(ab)/(1+sum(exp(ab)));
         
         arma::vec taui  = tauDraw.slice(ir).col(n);
         pr.elem(find((AAf(span(xpick,xpick+nalt-1),span::all)*taui)>0.01))*=0;
         pr.elem(find((prcs>exp(  tau_pr_Draw(n,ir)  ))))*=0;
         
         demcontainer.col(ir)=pr;
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }
       
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }











/////////////////////////////////////// 
// VD Compensatory - EV error
///////////////////////////////////////


 // [[Rcpp::export]]
 double vdl_e(arma::vec const& theta, 
             arma::uvec const& nalts,
             arma::vec const& sumpxs, 
             arma::vec const& X, 
             arma::vec const& P, 
             arma::mat const& A, 
             int ntask, int p ){
   
   //para
   arma::vec beta = theta(arma::span(0,p-4));
   double bud = exp(theta(p-1));
   double gamma = exp(theta(p-2));
   double sigma = exp(theta(p-3));
   
   //init ll
   double ll=0;
   int xpicker = 0;
   
   //task level
   for(int tt=0; tt<ntask; tt++){
     int nalt = nalts(tt);
     
     double osg = bud-sumpxs(tt);
     double jactemp=0;
     
     //alternative level
     for(int kk=0; kk<nalt; kk++){
       
       double x = X(xpicker);
       double p = P(xpicker);
       double ab = as_scalar(A.row(xpicker)*beta);
       
       if(x>0){
         //inside
         double lngx1 = log(gamma*x+1);
         double gt = -ab+log(p)+lngx1-log(osg);
         
         ll+= -exp(-gt/sigma)-gt/sigma-log(sigma);        
         //jacobian
         ll+=log(gamma)-lngx1;
         jactemp+=(gamma*x+1)*p/(osg*gamma);
         
       }else{
         //corner
         double gt = -ab+log(p)-log(osg);
         ll+=-exp(-gt/sigma);        
         //screening
         //(afull*tau)>0
         
       }
       xpicker+=1; //move up index for X,A,P
     }
     //add 2nd part of jacobian at task level
     ll+=log(jactemp+1);
   }
   return(ll);
 }


 // [[Rcpp::export]]
 vec vd2LL(mat const&Theta,
           vec const& XX, 
           vec const& PP,
           mat const& AA,
           uvec const& nalts,
           vec const& sumpxs,  
           ivec const& ntasks,  
           ivec const& xfr,  
           ivec const& xto,  
           ivec const& lfr,  
           ivec const& lto,
           int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, &sumpxs);
   vec ll_olds(N);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
   for(int n=0; n<N; n++){
     ll_olds(n) = ec_fast::vdl_e_fast(Theta.colptr(n), ds.resp[n], p);
   }
   
   return(ll_olds);
 }


 // [[Rcpp::export]]
 mat vd2LLs(cube const&THETAS,
            vec const& XX, 
            vec const& PP,
            mat const& AA,
            uvec const& nalts,
            vec const& sumpxs,  
            ivec const& ntasks,  
            ivec const& xfr,  
            ivec const& xto,  
            ivec const& lfr,  
            ivec const& lto,
            int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, &sumpxs);
   int R = THETAS.n_slices;
   mat ll_olds(N, R);
   
   for(int r=0; r<R; r++){
     Rcpp::checkUserInterrupt();
     mat const& Th = THETAS.slice(r);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
     for(int n=0; n<N; n++){
       ll_olds(n, r) = ec_fast::vdl_e_fast(Th.colptr(n), ds.resp[n], p);
     }
   }
   
   return(ll_olds);
 }



//i-level draws RWMH



// [[Rcpp::export]]
List loop_vd2_RWMH(vec const& XX,
                   vec const& PP,
                   mat const& AA,
                   uvec const& nalts,
                   vec const& sumpxs,
                   ivec const& ntasks,
                   ivec const& xfr,
                   ivec const& xto,
                   ivec const& lfr,
                   ivec const& lto,
                   int p, int N,
                   int R, int keep,
                   mat const& Bbar, mat const& A, double nu, mat const& V,
                   int tuneinterval = 30, double steptunestart = 0.5, int tunelength = 10000, int tunestart = 500,
                   int progressinterval = 100, int cores = 1,
                   std::string sampler = "rwmh", double min_osg = 0.0) {
  return ec_fast::run_vd_mcmc<true, 0, false, false>(
    XX, PP, AA, nullptr, nullptr, nalts, sumpxs, ntasks, xfr, xto, lfr, lto,
    p, N, R, keep, Bbar, A, nu, V,
    tuneinterval, steptunestart, tunelength, tunestart,
    progressinterval, cores, ec_fast::parse_sampler(sampler), min_osg);
}






/////////////////////////////////////// 
// VD Compensatory - Normal Error
///////////////////////////////////////


 // [[Rcpp::export]]
 double vdl_n(arma::vec const& theta, 
             arma::uvec const& nalts,
             arma::vec const& sumpxs, 
             arma::vec const& X, 
             arma::vec const& P, 
             arma::mat const& A, 
             int ntask, int p ){
   
   //para
   arma::vec beta = theta(arma::span(0,p-4));
   double bud = exp(theta(p-1));
   double gamma = exp(theta(p-2));
   double sigma = exp(theta(p-3));
   
   //init ll
   double ll=0;
   int xpicker = 0;
   
   //task level
   for(int tt=0; tt<ntask; tt++){
     int nalt = nalts(tt);
     
     double osg = bud-sumpxs(tt);
     double jactemp=0;
     
     //alternative level
     for(int kk=0; kk<nalt; kk++){
       
       double x = X(xpicker);
       double p = P(xpicker);
       double ab = as_scalar(A.row(xpicker)*beta);
       
       if(x>0){
         //inside
         double lngx1 = log(gamma*x+1);
         ll+=(log_normpdf((-ab+log(p)+lngx1-log(osg))/sigma)-log(sigma));
         
         //jacobian
         ll+=log(gamma)-lngx1;
         jactemp+=(gamma*x+1)*p/(osg*gamma);
         
       }else{
         //corner
         ll+=log(normcdf((-ab+log(p)-log(osg))/sigma));
         
       }
       xpicker+=1; //move up index for X,A,P
     }
     //add 2nd part of jacobian at task level
     ll+=log(jactemp+1);
   }
   return(ll);
 }


 // [[Rcpp::export]]
 vec vdnLL(mat const&Theta,
           vec const& XX, 
           vec const& PP,
           mat const& AA,
           uvec const& nalts,
           vec const& sumpxs,  
           ivec const& ntasks,  
           ivec const& xfr,  
           ivec const& xto,  
           ivec const& lfr,  
           ivec const& lto,
           int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, &sumpxs);
   vec ll_olds(N);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
   for(int n=0; n<N; n++){
     ll_olds(n) = ec_fast::vdl_n_fast(Theta.colptr(n), ds.resp[n], p);
   }
   
   return(ll_olds);
 }


 // [[Rcpp::export]]
 mat vdnLLs(cube const&THETAS,
            vec const& XX, 
            vec const& PP,
            mat const& AA,
            uvec const& nalts,
            vec const& sumpxs,  
            ivec const& ntasks,  
            ivec const& xfr,  
            ivec const& xto,  
            ivec const& lfr,  
            ivec const& lto,
            int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, &sumpxs);
   int R = THETAS.n_slices;
   mat ll_olds(N, R);
   
   for(int r=0; r<R; r++){
     Rcpp::checkUserInterrupt();
     mat const& Th = THETAS.slice(r);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
     for(int n=0; n<N; n++){
       ll_olds(n, r) = ec_fast::vdl_n_fast(Th.colptr(n), ds.resp[n], p);
     }
   }
   
   return(ll_olds);
 }



//i-level draws RWMH



// [[Rcpp::export]]
List loop_vdn_RWMH(vec const& XX,
                   vec const& PP,
                   mat const& AA,
                   uvec const& nalts,
                   vec const& sumpxs,
                   ivec const& ntasks,
                   ivec const& xfr,
                   ivec const& xto,
                   ivec const& lfr,
                   ivec const& lto,
                   int p, int N,
                   int R, int keep,
                   mat const& Bbar, mat const& A, double nu, mat const& V,
                   int tuneinterval = 30, double steptunestart = 0.5, int tunelength = 10000, int tunestart = 500,
                   int progressinterval = 100, int cores = 1,
                   std::string sampler = "rwmh", double min_osg = 0.0) {
  return ec_fast::run_vd_mcmc<false, 0, false, false>(
    XX, PP, AA, nullptr, nullptr, nalts, sumpxs, ntasks, xfr, xto, lfr, lto,
    p, N, R, keep, Bbar, A, nu, V,
    tuneinterval, steptunestart, tunelength, tunestart,
    progressinterval, cores, ec_fast::parse_sampler(sampler), min_osg);
}








/////////////////////////////////////// 
// VD Screening model
///////////////////////////////////////

///tauconst [nattrf,N] - 0 if bought, 1 if not and thus screenable



 // [[Rcpp::export]]
 double vdl_sr_n( arma::vec const& theta, 
                arma::ivec const& taui,
                arma::uvec const& nalts,
                arma::vec const& sumpxs, 
                arma::vec const& X, 
                arma::vec const& P, 
                arma::mat const& A, 
                arma::mat const& Afull, 
                int ntask, int p ){
   
   //para
   arma::vec beta = theta(arma::span(0,p-4));
   double bud = exp(theta(p-1));
   double gamma = exp(theta(p-2));
   double sigma = exp(theta(p-3));
   
   //init ll
   double ll=0;
   int xpicker = 0;
   
   //task level
   for(int tt=0; tt<ntask; tt++){
     int nalt = nalts(tt);
     double osg = bud-sumpxs(tt);
     double jactemp=0;
     
     //alternative level
     for(int kk=0; kk<nalt; kk++){
       double x = X(xpicker);
       double p = P(xpicker);
       double ab = as_scalar(A.row(xpicker)*beta);
       
       if(x>0){
         //inside
         double lngx1 = log(gamma*x+1);
         ll+=(log_normpdf((-ab+log(p)+lngx1-log(osg))/sigma)-log(sigma));
         
         //jacobian
         ll+=log(gamma)-lngx1;
         jactemp+=(gamma*x+1)*p/(osg*gamma);
         
       }else{
         
         //screening check
         if(as_scalar(Afull.row(xpicker)*taui)>(0.01)){
           
         }else{
           //corner
           ll+=log(normcdf((-ab+log(p)-log(osg))/sigma));
         }
         
       }
       xpicker+=1; //move up index for X,A,P
     }
     //add 2nd part of jacobian at task level
     ll+=log(jactemp+1);
   }
   return(ll);
 }
 
 // [[Rcpp::export]]
 double vdl_sr_e( arma::vec const& theta, 
                  arma::ivec const& taui,
                  arma::uvec const& nalts,
                  arma::vec const& sumpxs, 
                  arma::vec const& X, 
                  arma::vec const& P, 
                  arma::mat const& A, 
                  arma::mat const& Afull, 
                  int ntask, int p ){
   
   //para
   arma::vec beta = theta(arma::span(0,p-4));
   double bud = exp(theta(p-1));
   double gamma = exp(theta(p-2));
   double sigma = exp(theta(p-3));
   
   //init ll
   double ll=0;
   int xpicker = 0;
   
   //task level
   for(int tt=0; tt<ntask; tt++){
     int nalt = nalts(tt);
     double osg = bud-sumpxs(tt);
     double jactemp=0;
     
     //alternative level
     for(int kk=0; kk<nalt; kk++){
       double x = X(xpicker);
       double p = P(xpicker);
       double ab = as_scalar(A.row(xpicker)*beta);
       
       if(x>0){
         //inside
         double lngx1 = log(gamma*x+1);
         double gt = -ab+log(p)+lngx1-log(osg);
         ll+= -exp(-gt/sigma)-gt/sigma-log(sigma);        
         
         //jacobian
         ll+=log(gamma)-lngx1;
         jactemp+=(gamma*x+1)*p/(osg*gamma);
         
       }else{
         
         //screening check
         if(as_scalar(Afull.row(xpicker)*taui)>(0.01)){
           
         }else{
           //corner
           double gt = -ab+log(p)-log(osg);
           ll+=-exp(-gt/sigma);
         }
         
       }
       xpicker+=1; //move up index for X,A,P
     }
     //add 2nd part of jacobian at task level
     ll+=log(jactemp+1);
   }
   return(ll);
 }

 // [[Rcpp::export]]
 vec vdsr2LL( mat const&Theta,
              imat const&tauis,
              vec const& XX, 
              vec const& PP,
              mat const& AA,
              mat const& AAf,
              uvec const& nalts,
              vec const& sumpxs,  
              ivec const& ntasks,  
              ivec const& xfr,  
              ivec const& xto,  
              ivec const& lfr,  
              ivec const& lto,
              int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, &sumpxs, &AAf, true);
   vec ll_olds(N);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
   for(int n=0; n<N; n++){
     ll_olds(n) = ec_fast::vdl_sr_n_fast(Theta.colptr(n), tauis.colptr(n), ds.resp[n], p);
   }
   
   return(ll_olds);
 }



 // [[Rcpp::export]]
 mat vdsr2LLs(cube const&THETAS,
              icube const&TAUIS,
              vec const& XX, 
              vec const& PP,
              mat const& AA,
              mat const& AAf,
              uvec const& nalts,
              vec const& sumpxs,  
              ivec const& ntasks,  
              ivec const& xfr,  
              ivec const& xto,  
              ivec const& lfr,  
              ivec const& lto,
              int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, &sumpxs, &AAf, true);
   int R = THETAS.n_slices;
   mat ll_olds(N, R);
   
   for(int r=0; r<R; r++){
     Rcpp::checkUserInterrupt();
     mat const& Th = THETAS.slice(r);
     imat const& Ta = TAUIS.slice(r);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
     for(int n=0; n<N; n++){
       ll_olds(n, r) = ec_fast::vdl_sr_n_fast(Th.colptr(n), Ta.colptr(n), ds.resp[n], p);
     }
   }
   
   return(ll_olds);
 }



 // [[Rcpp::export]]
 vec vdsreLL( mat const&Theta,
              imat const&tauis,
              vec const& XX, 
              vec const& PP,
              mat const& AA,
              mat const& AAf,
              uvec const& nalts,
              vec const& sumpxs,  
              ivec const& ntasks,  
              ivec const& xfr,  
              ivec const& xto,  
              ivec const& lfr,  
              ivec const& lto,
              int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, &sumpxs, &AAf, true);
   vec ll_olds(N);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
   for(int n=0; n<N; n++){
     ll_olds(n) = ec_fast::vdl_sr_e_fast(Theta.colptr(n), tauis.colptr(n), ds.resp[n], p);
   }
   
   return(ll_olds);
 }
 
 
 
 // [[Rcpp::export]]
 mat vdsreLLs(cube const&THETAS,
              icube const&TAUIS,
              vec const& XX, 
              vec const& PP,
              mat const& AA,
              mat const& AAf,
              uvec const& nalts,
              vec const& sumpxs,  
              ivec const& ntasks,  
              ivec const& xfr,  
              ivec const& xto,  
              ivec const& lfr,  
              ivec const& lto,
              int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, &sumpxs, &AAf, true);
   int R = THETAS.n_slices;
   mat ll_olds(N, R);
   
   for(int r=0; r<R; r++){
     Rcpp::checkUserInterrupt();
     mat const& Th = THETAS.slice(r);
     imat const& Ta = TAUIS.slice(r);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
     for(int n=0; n<N; n++){
       ll_olds(n, r) = ec_fast::vdl_sr_e_fast(Th.colptr(n), Ta.colptr(n), ds.resp[n], p);
     }
   }
   
   return(ll_olds);
 }
 



 
 

 
 
 //loop_vdrs2_RWMH
 
 
// [[Rcpp::export]]
List loop_vdsr_n_RWMH(vec const& XX,
                      vec const& PP,
                      mat const& AA,
                      mat const& AAf,
                      imat const& tauconst,
                      uvec const& nalts,
                      vec const& sumpxs,
                      ivec const& ntasks,
                      ivec const& xfr,
                      ivec const& xto,
                      ivec const& lfr,
                      ivec const& lto,
                      int p, int N,
                      int R, int keep,
                      mat const& Bbar, mat const& A, double nu, mat const& V,
                      int tuneinterval = 30, double steptunestart = 0.5, int tunelength = 10000, int tunestart = 500,
                      int progressinterval = 100, int cores = 1,
                      std::string sampler = "rwmh", double min_osg = 0.0) {
  return ec_fast::run_vd_mcmc<false, 0, true, false>(
    XX, PP, AA, &AAf, &tauconst, nalts, sumpxs, ntasks, xfr, xto, lfr, lto,
    p, N, R, keep, Bbar, A, nu, V,
    tuneinterval, steptunestart, tunelength, tunestart,
    progressinterval, cores, ec_fast::parse_sampler(sampler), min_osg);
}

 
// [[Rcpp::export]]
List loop_vdsr_e_RWMH(vec const& XX,
                      vec const& PP,
                      mat const& AA,
                      mat const& AAf,
                      imat const& tauconst,
                      uvec const& nalts,
                      vec const& sumpxs,
                      ivec const& ntasks,
                      ivec const& xfr,
                      ivec const& xto,
                      ivec const& lfr,
                      ivec const& lto,
                      int p, int N,
                      int R, int keep,
                      mat const& Bbar, mat const& A, double nu, mat const& V,
                      int tuneinterval = 30, double steptunestart = 0.5, int tunelength = 10000, int tunestart = 500,
                      int progressinterval = 100, int cores = 1,
                      std::string sampler = "rwmh", double min_osg = 0.0) {
  return ec_fast::run_vd_mcmc<true, 0, true, false>(
    XX, PP, AA, &AAf, &tauconst, nalts, sumpxs, ntasks, xfr, xto, lfr, lto,
    p, N, R, keep, Bbar, A, nu, V,
    tuneinterval, steptunestart, tunelength, tunestart,
    progressinterval, cores, ec_fast::parse_sampler(sampler), min_osg);
}
 




///////////////////////////////////////////////
// Volumetric - Conjunctive Screening, including price tag
///////////////////////////////////////////////


 // [[Rcpp::export]]
 double vdl_srpr_n( arma::vec const& theta, 
                 arma::ivec const& taui,
                 double tau_pr,
                 arma::uvec const& nalts,
                 arma::vec const& sumpxs, 
                 arma::vec const& X, 
                 arma::vec const& P, 
                 arma::mat const& A, 
                 arma::mat const& Afull, 
                 int ntask, int p ){
   
   //para
   arma::vec beta = theta(arma::span(0,p-4));
   double bud   = exp(theta(p-1));
   double gamma = exp(theta(p-2));
   double sigma = exp(theta(p-3));
   
   //init ll
   double ll=0;
   int xpicker = 0;
   
   //task level
   for(int tt=0; tt<ntask; tt++){
     int nalt = nalts(tt);
     double osg = bud-sumpxs(tt);
     double jactemp=0;
     
     //alternative level
     for(int kk=0; kk<nalt; kk++){
       double x = X(xpicker);
       double p = P(xpicker);
       double ab = as_scalar(A.row(xpicker)*beta);
       
       if(x>0){
         //inside
         double lngx1 = log(gamma*x+1);
         ll+=(log_normpdf((-ab+log(p)+lngx1-log(osg))/sigma)-log(sigma));
         
         //jacobian
         ll+=log(gamma)-lngx1;
         jactemp+=(gamma*x+1)*p/(osg*gamma);
         
       }else{
         //screening check; acceptable price and attributes
         if(as_scalar(Afull.row(xpicker)*taui)>(0.01)){
           
         }else{
           //check price tag screen
           if(p<=exp(tau_pr)){
             //corner
             ll+=log(normcdf((-ab+log(p)-log(osg))/sigma));
           }
         }
       }
       xpicker+=1; //move up index for X,A,P
     }
     //add 2nd part of jacobian at task level
     ll+=log(jactemp+1);
   }
   return(ll);
 }

 // [[Rcpp::export]]
 double vdl_srpr_e( arma::vec const& theta, 
                    arma::ivec const& taui,
                    double tau_pr,
                    arma::uvec const& nalts,
                    arma::vec const& sumpxs, 
                    arma::vec const& X, 
                    arma::vec const& P, 
                    arma::mat const& A, 
                    arma::mat const& Afull, 
                    int ntask, int p ){
   
   //para
   arma::vec beta = theta(arma::span(0,p-4));
   double bud   = exp(theta(p-1));
   double gamma = exp(theta(p-2));
   double sigma = exp(theta(p-3));
   
   //init ll
   double ll=0;
   int xpicker = 0;
   
   //task level
   for(int tt=0; tt<ntask; tt++){
     int nalt = nalts(tt);
     double osg = bud-sumpxs(tt);
     double jactemp=0;
     
     //alternative level
     for(int kk=0; kk<nalt; kk++){
       double x = X(xpicker);
       double p = P(xpicker);
       double ab = as_scalar(A.row(xpicker)*beta);
       
       if(x>0){
         //inside
         double lngx1 = log(gamma*x+1);
         double gt = -ab+log(p)+lngx1-log(osg);
         ll+= -exp(-gt/sigma)-gt/sigma-log(sigma);  
         //jacobian
         ll+=log(gamma)-lngx1;
         jactemp+=(gamma*x+1)*p/(osg*gamma);
         
       }else{
         //screening check; acceptable price and attributes
         if(as_scalar(Afull.row(xpicker)*taui)>(0.01)){
           
         }else{
           //check price tag screen
           if(p<=exp(tau_pr)){
             //corner
             double gt = -ab+log(p)-log(osg);
             ll+=-exp(-gt/sigma); 
           }
         }
       }
       xpicker+=1; //move up index for X,A,P
     }
     //add 2nd part of jacobian at task level
     ll+=log(jactemp+1);
   }
   return(ll);
 }
 


 
 








 
 
 





// [[Rcpp::export]]
List loop_vdsrpr_n_RWMH(vec const& XX,
                        vec const& PP,
                        mat const& AA,
                        mat const& AAf,
                        imat const& tauconst,
                        uvec const& nalts,
                        vec const& sumpxs,
                        ivec const& ntasks,
                        ivec const& xfr,
                        ivec const& xto,
                        ivec const& lfr,
                        ivec const& lto,
                        int p, int N,
                        int R, int keep,
                        mat const& Bbar, mat const& A, double nu, mat const& V,
                        int tuneinterval = 30, double steptunestart = 0.5, int tunelength = 10000, int tunestart = 500,
                        int progressinterval = 100, int cores = 1,
                        std::string sampler = "rwmh", double min_osg = 0.0) {
  return ec_fast::run_vd_mcmc<false, 0, true, true>(
    XX, PP, AA, &AAf, &tauconst, nalts, sumpxs, ntasks, xfr, xto, lfr, lto,
    p, N, R, keep, Bbar, A, nu, V,
    tuneinterval, steptunestart, tunelength, tunestart,
    progressinterval, cores, ec_fast::parse_sampler(sampler), min_osg);
}

// [[Rcpp::export]]
List loop_vdsrpr_e_RWMH(vec const& XX,
                        vec const& PP,
                        mat const& AA,
                        mat const& AAf,
                        imat const& tauconst,
                        uvec const& nalts,
                        vec const& sumpxs,
                        ivec const& ntasks,
                        ivec const& xfr,
                        ivec const& xto,
                        ivec const& lfr,
                        ivec const& lto,
                        int p, int N,
                        int R, int keep,
                        mat const& Bbar, mat const& A, double nu, mat const& V,
                        int tuneinterval = 30, double steptunestart = 0.5, int tunelength = 10000, int tunestart = 500,
                        int progressinterval = 100, int cores = 1,
                        std::string sampler = "rwmh", double min_osg = 0.0) {
  return ec_fast::run_vd_mcmc<true, 0, true, true>(
    XX, PP, AA, &AAf, &tauconst, nalts, sumpxs, ntasks, xfr, xto, lfr, lto,
    p, N, R, keep, Bbar, A, nu, V,
    tuneinterval, steptunestart, tunelength, tunestart,
    progressinterval, cores, ec_fast::parse_sampler(sampler), min_osg);
}


 // [[Rcpp::export]]
 vec vdsrprLL(mat const&Theta,
              imat const&tauis,
              vec const&tau_prs,
              vec const& XX, 
              vec const& PP,
              mat const& AA,
              mat const& AAf,
              uvec const& nalts,
              vec const& sumpxs,  
              ivec const& ntasks,  
              ivec const& xfr,  
              ivec const& xto,  
              ivec const& lfr,  
              ivec const& lto,
              int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, &sumpxs, &AAf, true);
   vec ll_olds(N);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
   for(int n=0; n<N; n++){
     ll_olds(n) = ec_fast::vdl_srpr_n_fast(Theta.colptr(n), tauis.colptr(n), tau_prs(n), ds.resp[n], p);
   }
   
   return(ll_olds);
 }


 // [[Rcpp::export]]
 mat vdsrprLLs(cube const&THETAS,
               icube const&TAUIS,
               mat const&TAU_PR,
               vec const& XX, 
               vec const& PP,
               mat const& AA,
               mat const& AAf,
               uvec const& nalts,
               vec const& sumpxs,  
               ivec const& ntasks,  
               ivec const& xfr,  
               ivec const& xto,  
               ivec const& lfr,  
               ivec const& lto,
               int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, &sumpxs, &AAf, true);
   int R = THETAS.n_slices;
   mat ll_olds(N, R);
   
   for(int r=0; r<R; r++){
     Rcpp::checkUserInterrupt();
     mat const& Th = THETAS.slice(r);
     imat const& Ta = TAUIS.slice(r);
     double const* tp = TAU_PR.colptr(r);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
     for(int n=0; n<N; n++){
       ll_olds(n, r) = ec_fast::vdl_srpr_n_fast(Th.colptr(n), Ta.colptr(n), tp[n], ds.resp[n], p);
     }
   }
   
   return(ll_olds);
 }


 // [[Rcpp::export]]
 vec vdsrpreLL(mat const&Theta,
              imat const&tauis,
              vec const&tau_prs,
              vec const& XX, 
              vec const& PP,
              mat const& AA,
              mat const& AAf,
              uvec const& nalts,
              vec const& sumpxs,  
              ivec const& ntasks,  
              ivec const& xfr,  
              ivec const& xto,  
              ivec const& lfr,  
              ivec const& lto,
              int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, &sumpxs, &AAf, true);
   vec ll_olds(N);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
   for(int n=0; n<N; n++){
     ll_olds(n) = ec_fast::vdl_srpr_e_fast(Theta.colptr(n), tauis.colptr(n), tau_prs(n), ds.resp[n], p);
   }
   
   return(ll_olds);
 }
 
 
 // [[Rcpp::export]]
 mat vdsrpreLLs(cube const&THETAS,
               icube const&TAUIS,
               mat const&TAU_PR,
               vec const& XX, 
               vec const& PP,
               mat const& AA,
               mat const& AAf,
               uvec const& nalts,
               vec const& sumpxs,  
               ivec const& ntasks,  
               ivec const& xfr,  
               ivec const& xto,  
               ivec const& lfr,  
               ivec const& lto,
               int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, &sumpxs, &AAf, true);
   int R = THETAS.n_slices;
   mat ll_olds(N, R);
   
   for(int r=0; r<R; r++){
     Rcpp::checkUserInterrupt();
     mat const& Th = THETAS.slice(r);
     imat const& Ta = TAUIS.slice(r);
     double const* tp = TAU_PR.colptr(r);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
     for(int n=0; n<N; n++){
       ll_olds(n, r) = ec_fast::vdl_srpr_e_fast(Th.colptr(n), Ta.colptr(n), tp[n], ds.resp[n], p);
     }
   }
   
   return(ll_olds);
 }
 
 
/////////////////////////////////////// 
// VD Set-Size Compensatory - EV error
///////////////////////////////////////



 // [[Rcpp::export]]
 double vdl_ss(arma::vec const& theta, 
               arma::uvec const& nalts,
               arma::vec const& sumpxs, 
               arma::vec const& X, 
               arma::vec const& P, 
               arma::mat const& A, 
               int ntask, int p ){
   
   //para
   arma::vec beta = theta(arma::span(0,p-5));
   double bud      = exp(theta(p-1));
   double gamma    = exp(theta(p-2));
   double sigma    = exp(theta(p-3));
   double xi       = exp(theta(p-4));
   
   //init ll
   double ll=0;
   int xpicker = 0;
   
   //task level
   for(int tt=0; tt<ntask; tt++){
     int nalt = nalts(tt);
     
     double osg = bud-sumpxs(tt);
     double jactemp=0;
     
     
     //alternative level
     for(int kk=0; kk<nalt; kk++){
       
       double x = X(xpicker);
       double p = P(xpicker);
       double ab = as_scalar(A.row(xpicker)*beta);
       
       if(x>0){
         //inside
         double lngx1 = log(gamma*x+1);
         //ll+=(log_normpdf((-ab+log(p)+lngx1-log(osg)+log(xi*nalt+1))/sigma)-log(sigma));
         
         double gt = -ab+log(p)+lngx1-log(osg)+log(xi*nalt+1);
         // ll+=(log_normpdf((-ab+log(p)+lngx1-log(osg)+log(xi*nalt+1))/sigma)-log(sigma));
         
         ll+= -exp(-gt/sigma)-gt/sigma-log(sigma);
         
         //sum(-gt.elem( find(xav>0) )/sigma-log(sigma));  
         
         //jacobian
         ll+=log(gamma)-lngx1;
         jactemp+=(gamma*x+1)*p/(osg*gamma);
         
       }else{
         //corner
         // ll+=log(normcdf((-ab+log(p)+log(gamma*x+1)-log(osg))/sigma));
         
         double gt = -ab+log(p)-log(osg)+log(xi*nalt+1);
         ll+=-exp(-gt/sigma);
         
         
       }
       xpicker+=1; //move up index for X,A,P
     }
     //add 2nd part of jacobian at task level
     ll+=log(jactemp+1);
   }
   return(ll);
 }



//i-level draws RWMH



// [[Rcpp::export]]
List loop_vd_ss_RWMH(vec const& XX,
                     vec const& PP,
                     mat const& AA,
                     uvec const& nalts,
                     vec const& sumpxs,
                     ivec const& ntasks,
                     ivec const& xfr,
                     ivec const& xto,
                     ivec const& lfr,
                     ivec const& lto,
                     int p, int N,
                     int R, int keep,
                     mat const& Bbar, mat const& A, double nu, mat const& V,
                     int tuneinterval = 30, double steptunestart = 0.5, int tunelength = 10000, int tunestart = 500,
                     int progressinterval = 100, int cores = 1,
                     std::string sampler = "rwmh", double min_osg = 0.0) {
  return ec_fast::run_vd_mcmc<true, 1, false, false>(
    XX, PP, AA, nullptr, nullptr, nalts, sumpxs, ntasks, xfr, xto, lfr, lto,
    p, N, R, keep, Bbar, A, nu, V,
    tuneinterval, steptunestart, tunelength, tunestart,
    progressinterval, cores, ec_fast::parse_sampler(sampler), min_osg);
}





/////////////////////////////////////// 
// VD Set-Size (with quadratic term) Compensatory - EV error
///////////////////////////////////////



 // [[Rcpp::export]]
 double vdl_ssQ(arma::vec const& theta, 
                arma::uvec const& nalts,
                arma::vec const& sumpxs, 
                arma::vec const& X, 
                arma::vec const& P, 
                arma::mat const& A, 
                int ntask, int p ){
   
   //para
   arma::vec beta = theta(arma::span(0,p-6));
   double bud      = exp(theta(p-1));
   double gamma    = exp(theta(p-2));
   double sigma    = exp(theta(p-3));
   double xi       = exp(theta(p-4));
   double tau      = exp(theta(p-5));
   
   
   //init ll
   double ll=0;
   int xpicker = 0;
   
   //task level
   for(int tt=0; tt<ntask; tt++){
     int nalt = nalts(tt);
     
     double osg = bud-sumpxs(tt);
     double jactemp=0;
     
     
     //alternative level
     for(int kk=0; kk<nalt; kk++){
       
       double x = X(xpicker);
       double p = P(xpicker);
       double ab = as_scalar(A.row(xpicker)*beta);
       
       if(x>0){
         //inside
         double lngx1 = log(gamma*x+1);
         //ll+=(log_normpdf((-ab+log(p)+lngx1-log(osg)+log(xi*nalt+1))/sigma)-log(sigma));
         
         double gt = -ab+log(p)+lngx1-log(osg)+log(xi*nalt+1+tau*(nalt*nalt));
         
         // double gt = -ab+log(p)+lngx1-log(osg)+
         //   log(xi*pow(nalt,tau)+1);
         
         
         // ll+=(log_normpdf((-ab+log(p)+lngx1-log(osg)+log(xi*nalt+1))/sigma)-log(sigma));
         
         ll+= -exp(-gt/sigma)-gt/sigma-log(sigma);
         
         //sum(-gt.elem( find(xav>0) )/sigma-log(sigma));  
         
         //jacobian
         ll+=log(gamma)-lngx1;
         jactemp+=(gamma*x+1)*p/(osg*gamma);
         
       }else{
         //corner
         // ll+=log(normcdf((-ab+log(p)+log(gamma*x+1)-log(osg))/sigma));
         
         double gt = -ab+log(p)-log(osg)+log(xi*nalt+1+tau*(nalt*nalt) );
         ll+=-exp(-gt/sigma);
         
         //screening
         //(afull*tau)>0
         
       }
       xpicker+=1; //move up index for X,A,P
     }
     //add 2nd part of jacobian at task level
     ll+=log(jactemp+1);
   }
   return(ll);
 }


//i-level draws RWMH



// [[Rcpp::export]]
List loop_vd_ssQ_RWMH(vec const& XX,
                      vec const& PP,
                      mat const& AA,
                      uvec const& nalts,
                      vec const& sumpxs,
                      ivec const& ntasks,
                      ivec const& xfr,
                      ivec const& xto,
                      ivec const& lfr,
                      ivec const& lto,
                      int p, int N,
                      int R, int keep,
                      mat const& Bbar, mat const& A, double nu, mat const& V,
                      int tuneinterval = 30, double steptunestart = 0.5, int tunelength = 10000, int tunestart = 500,
                      int progressinterval = 100, int cores = 1,
                      std::string sampler = "rwmh", double min_osg = 0.0) {
  return ec_fast::run_vd_mcmc<true, 2, false, false>(
    XX, PP, AA, nullptr, nullptr, nalts, sumpxs, ntasks, xfr, xto, lfr, lto,
    p, N, R, keep, Bbar, A, nu, V,
    tuneinterval, steptunestart, tunelength, tunestart,
    progressinterval, cores, ec_fast::parse_sampler(sampler), min_osg);
}






 // [[Rcpp::export]]
 vec vdss_LL(mat const&Theta,
             vec const& XX, 
             vec const& PP,
             mat const& AA,
             uvec const& nalts,
             vec const& sumpxs,  
             ivec const& ntasks,  
             ivec const& xfr,  
             ivec const& xto,  
             ivec const& lfr,  
             ivec const& lto,
             int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, &sumpxs);
   vec ll_olds(N);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
   for(int n=0; n<N; n++){
     ll_olds(n) = ec_fast::vdl_ss_fast(Theta.colptr(n), ds.resp[n], p);
   }
   
   return(ll_olds);
 }


 // [[Rcpp::export]]
 mat vdss_LLs(cube const&THETAS,
              vec const& XX, 
              vec const& PP,
              mat const& AA,
              uvec const& nalts,
              vec const& sumpxs,  
              ivec const& ntasks,  
              ivec const& xfr,  
              ivec const& xto,  
              ivec const& lfr,  
              ivec const& lto,
              int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, &sumpxs);
   int R = THETAS.n_slices;
   mat ll_olds(N, R);
   
   for(int r=0; r<R; r++){
     Rcpp::checkUserInterrupt();
     mat const& Th = THETAS.slice(r);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
     for(int n=0; n<N; n++){
       ll_olds(n, r) = ec_fast::vdl_ss_fast(Th.colptr(n), ds.resp[n], p);
     }
   }
   
   return(ll_olds);
 }

 // [[Rcpp::export]]
 vec vdssQ_LL(mat const&Theta,
              vec const& XX, 
              vec const& PP,
              mat const& AA,
              uvec const& nalts,
              vec const& sumpxs,  
              ivec const& ntasks,  
              ivec const& xfr,  
              ivec const& xto,  
              ivec const& lfr,  
              ivec const& lto,
              int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, &sumpxs);
   vec ll_olds(N);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
   for(int n=0; n<N; n++){
     ll_olds(n) = ec_fast::vdl_ssQ_fast(Theta.colptr(n), ds.resp[n], p);
   }
   
   return(ll_olds);
 }

 // [[Rcpp::export]]
 mat vdssQ_LLs(cube const&THETAS,
               vec const& XX, 
               vec const& PP,
               mat const& AA,
               uvec const& nalts,
               vec const& sumpxs,  
               ivec const& ntasks,  
               ivec const& xfr,  
               ivec const& xto,  
               ivec const& lfr,  
               ivec const& lto,
               int p, int N, int cores=1){
   
   ec_fast::RespDataset ds;
   ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, N, &sumpxs);
   int R = THETAS.n_slices;
   mat ll_olds(N, R);
   
   for(int r=0; r<R; r++){
     Rcpp::checkUserInterrupt();
     mat const& Th = THETAS.slice(r);
#pragma omp parallel for schedule(static) num_threads(std::max(1, cores))
     for(int n=0; n<N; n++){
       ll_olds(n, r) = ec_fast::vdl_ssQ_fast(Th.colptr(n), ds.resp[n], p);
     }
   }
   
   return(ll_olds);
 }










//////////////////////////////////////////
// demand estimation stuff
//////////////////////////////////////////



 // [[Rcpp::export]]
 vec vd_demand(arma::vec psi, double gamma, double E, vec prices) {
   arma::vec rho1    = prices / (psi);
   arma::uvec rho_ord= arma::stable_sort_index(rho1);
   rho1              = rho1.elem(rho_ord);
   
   int J = prices.size();
   int rhos = rho1.size();
   
   arma::vec rho(rhos+2);
   rho(0) = 0;
   rho(rhos+1) = R_PosInf;
   for (int i = 1; i <rhos+1; ++i){
     rho(i) = rho1(i-1);
   }
   
   arma::vec psi_ord     = psi.elem(rho_ord);
   arma::vec prices_ord  = prices.elem(rho_ord);
   double a = gamma*E;
   double b = gamma;
   double k = 0;
   double z = a/b;
   
   while( (z<=rho[k]) || (z>rho[k+1]) ){
     a=a+arma::as_scalar(prices_ord[k]);
     b=b+arma::as_scalar(psi_ord[k]);
     z=a/b;
     k=k+1;
   }
   arma::vec x = (psi_ord*z-prices_ord) /  (gamma*prices_ord);
   for (int i = k; i <J; ++i){
     x(i) = 0;
   }
   arma::vec X =x.elem(arma::stable_sort_index(arma::conv_to<arma::vec>::from(rho_ord)));
   return(X);
 }






// ------------- - - - - - - - -
// standard volumetric - ev error
// ------------- - - - - - - - - 



 //[[Rcpp::export]]
 arma::field<arma::vec> des_dem_vdm(vec const& PP,   //price (vectorised)
                                    mat const& AA,   //attr-lvls (vectorised)
                                    uvec const& nalts,
                                    ivec const& ntasks,  
                                    ivec const& xfr,  //indexing variables
                                    ivec const& xto,  
                                    ivec const& lfr,  
                                    ivec const& lto,
                                    ivec const& tlens,
                                    cube const& thetaDraw, 
                                    int cores=1){
   
   // vd2dem
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = xfr.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   auto rngs = ec_fast::make_indexed_rngs(R);
   [[maybe_unused]] const int nthreads = std::max(1, cores);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     
     uvec const& nalts_i=nalts.subvec(lfr(n),lto(n));
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts_i(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs= PP(span(xpick,xpick+nalt-1));
       arma::mat Atask = AA(span(xpick,xpick+nalt-1),span::all);
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(nthreads)
       for (int ir = 0; ir <R; ++ir){
         auto& rng = rngs[ir];
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-4));
         double sigma    = exp(theta(p-3));
         double gamma    = exp(theta(p-2));
         double E        = exp(theta(p-1));
         
         //compute psi
         arma::vec psi = exp(Atask*beta + rng.revd0_vec(nalt, sigma)); 
         
         //find opt demand
         arma::vec dem = vd_demand(psi, gamma, E, prcs);
         
         demcontainer.col(ir)=dem;
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }   
       
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }


// ------------- - - - - - - - -
// standard volumetric - Normal error
// ------------- - - - - - - - - 


 //[[Rcpp::export]]
 arma::field<arma::vec> des_dem_vdmn(vec const& PP,
                                     mat const& AA,
                                     uvec const& nalts,
                                     ivec const& ntasks,  
                                     ivec const& xfr,
                                     ivec const& xto,  
                                     ivec const& lfr,  
                                     ivec const& lto,
                                     ivec const& tlens,
                                     cube const& thetaDraw, 
                                     int cores=1){
   
   // vd2dem
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = xfr.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   auto rngs = ec_fast::make_indexed_rngs(R);
   [[maybe_unused]] const int nthreads = std::max(1, cores);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     uvec const& nalts_i=nalts.subvec(lfr(n),lto(n));
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts_i(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs= PP(span(xpick,xpick+nalt-1));
       arma::mat Atask = AA(span(xpick,xpick+nalt-1),span::all);
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(nthreads)
       for (int ir = 0; ir <R; ++ir){
         auto& rng = rngs[ir];
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-4));
         double gamma    = exp(theta(p-2));
         double E        = exp(theta(p-1));
         double sigma    = exp(theta(p-3));
         
         //compute psi
         arma::vec psi = exp(Atask*beta + sigma*rng.randn_vec(nalt)); 
         
         //find opt demand
         arma::vec dem = vd_demand(psi, gamma, E, prcs);
         demcontainer.col(ir)=dem;
         
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       } 
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }


// ------------- - - - - - - - -
//standard volumetric - error argument
// ------------- - - - - - - - - 



 //[[Rcpp::export]]
 arma::field<arma::vec> der_dem_vdm(vec const& PP,
                                    mat const& AA,
                                    uvec const& nalts,
                                    ivec const& ntasks,  
                                    ivec const& xfr,
                                    ivec const& xto,  
                                    ivec const& lfr,  
                                    ivec const& lto,
                                    ivec const& tlens,
                                    cube const& thetaDraw, 
                                    mat const& epsilon,
                                    int cores=1){
   
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     uvec const& nalts_i=nalts.subvec(lfr(n),lto(n));
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts_i(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs= PP(span(xpick,xpick+nalt-1));
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(cores)
       for (int ir = 0; ir <R; ++ir){
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-4));
         double gamma    = exp(theta(p-2));
         double E        = exp(theta(p-1));
         double sigma    = exp(theta(p-3));
         
         //compute psi
         arma::vec psi = exp(AA(span(xpick,xpick+nalt-1),span::all)*beta +
           sigma*epsilon(span(xpick,xpick+nalt-1), ir) ); 
         
         //find opt demand
         arma::vec dem = vd_demand(psi, gamma, E, prcs);
         demcontainer.col(ir)=dem;
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }   
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }



// ------------- - - - - - - - -
//conjunctive volumetric - normal error
// ------------- - - - - - - - - 


 //[[Rcpp::export]]
 arma::field<arma::vec> des_dem_vdm_screen(vec const& PP,
                                           mat const& AA,
                                           mat const& AAf,
                                           uvec const& nalts,
                                           uvec const& tlens,
                                           ivec const& ntasks,  
                                           ivec const& xfr,
                                           ivec const& xto,  
                                           ivec const& lfr,  
                                           ivec const& lto,
                                           cube const& thetaDraw,
                                           cube const& tauDraw, 
                                           int cores=1){
   
   // vdsr2dem
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   auto rngs = ec_fast::make_indexed_rngs(R);
   [[maybe_unused]] const int nthreads = std::max(1, cores);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     uvec const& nalts_i=nalts.subvec(lfr(n),lto(n));
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts_i(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs= PP(span(xpick,xpick+nalt-1));
       arma::mat Atask = AA(span(xpick,xpick+nalt-1),span::all);
       arma::mat Aftask = AAf(span(xpick,xpick+nalt-1),span::all);
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(nthreads)
       for (int ir = 0; ir <R; ++ir){
         auto& rng = rngs[ir];
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-4));
         double sigma    = exp(theta(p-3));
         double gamma    = exp(theta(p-2));
         double E        = exp(theta(p-1));
         arma::vec taui  = tauDraw.slice(ir).col(n);
         
         //compute psi
         arma::vec psi = exp(Atask*beta + sigma*rng.randn_vec(nalt)); 
         
         //screen
         psi.elem(find((Aftask*taui)>0.01))*=0;
         
         //find opt demand
         arma::vec dem = vd_demand(psi, gamma, E, prcs);
         demcontainer.col(ir)=dem;
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }  
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }

 // ------------- - - - - - - - -
 //conjunctive volumetric - EV1 error
 // ------------- - - - - - - - - 
 
 
 //[[Rcpp::export]]
 arma::field<arma::vec> des_ev_dem_vdm_screen(vec const& PP,
                                              mat const& AA,
                                              mat const& AAf,
                                              uvec const& nalts,
                                              uvec const& tlens,
                                              ivec const& ntasks,  
                                              ivec const& xfr,
                                              ivec const& xto,  
                                              ivec const& lfr,  
                                              ivec const& lto,
                                              cube const& thetaDraw,
                                              cube const& tauDraw, 
                                              int cores=1){
   
   // vdsr2dem
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   auto rngs = ec_fast::make_indexed_rngs(R);
   [[maybe_unused]] const int nthreads = std::max(1, cores);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     uvec const& nalts_i=nalts.subvec(lfr(n),lto(n));
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts_i(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs= PP(span(xpick,xpick+nalt-1));
       arma::mat Atask = AA(span(xpick,xpick+nalt-1),span::all);
       arma::mat Aftask = AAf(span(xpick,xpick+nalt-1),span::all);
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(nthreads)
       for (int ir = 0; ir <R; ++ir){
         auto& rng = rngs[ir];
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-4));
         double sigma    = exp(theta(p-3));
         double gamma    = exp(theta(p-2));
         double E        = exp(theta(p-1));
         arma::vec taui  = tauDraw.slice(ir).col(n);
         
         //compute psi
         arma::vec psi = exp(Atask*beta + rng.revd0_vec(nalt, sigma)); 
         
         //screen
         psi.elem(find((Aftask*taui)>0.01))*=0;
         
         //find opt demand
         arma::vec dem = vd_demand(psi, gamma, E, prcs);
         demcontainer.col(ir)=dem;
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }  
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }

// ------------- - - - - - - - -
// conjunctive volumetric - error argument
// ------------- - - - - - - - - 


 //[[Rcpp::export]]
 arma::field<arma::vec> der_dem_vdm_screen(vec const& PP,
                                           mat const& AA,
                                           mat const& AAf,
                                           uvec const& nalts,
                                           uvec const& tlens,  //
                                           ivec const& ntasks,  
                                           ivec const& xfr,  //
                                           ivec const& xto,  
                                           ivec const& lfr,  
                                           ivec const& lto,
                                           cube const& thetaDraw,
                                           cube const& tauDraw,
                                           mat const& epsilon,
                                           int cores=1){
   // vdsr2dem
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     uvec const& nalts_i=nalts.subvec(lfr(n),lto(n));
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts_i(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs= PP(span(xpick,xpick+nalt-1));
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(cores)
       for (int ir = 0; ir <R; ++ir){
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-4));
         double gamma    = exp(theta(p-2));
         double E        = exp(theta(p-1));
         double sigma    = exp(theta(p-3));
         arma::vec taui  = tauDraw.slice(ir).col(n);
         
         //compute psi
         arma::vec psi = exp(AA(span(xpick,xpick+nalt-1),span::all)*beta +
           sigma*epsilon(span(xpick,xpick+nalt-1),ir) ); 
         
         //screen
         psi.elem(find((AAf(span(xpick,xpick+nalt-1),span::all)*taui)>0.01))*=0;
         
         //find opt demand
         arma::vec dem = vd_demand(psi, gamma, E, prcs);
         demcontainer.col(ir)=dem;
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }   
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }


// ------------- - - - - - - - -
// conjunctive volumetric - normal error
// ------------- - - - - - - - - 
// screening includes screening on price tags


 //[[Rcpp::export]]
 arma::field<arma::vec> des_dem_vdm_screenpr(vec const& PP,
                                             mat const& AA,
                                             mat const& AAf,
                                             uvec const& nalts,
                                             uvec const& tlens,
                                             ivec const& ntasks,  
                                             ivec const& xfr,
                                             ivec const& xto,  
                                             ivec const& lfr,  
                                             ivec const& lto,
                                             cube const& thetaDraw,
                                             cube const& tauDraw, 
                                             mat const& tau_pr_Draw,
                                             int cores=1){
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   auto rngs = ec_fast::make_indexed_rngs(R);
   [[maybe_unused]] const int nthreads = std::max(1, cores);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     uvec const& nalts_i=nalts.subvec(lfr(n),lto(n));
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts_i(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs= PP(span(xpick,xpick+nalt-1));
       arma::mat Atask = AA(span(xpick,xpick+nalt-1),span::all);
       arma::mat Aftask = AAf(span(xpick,xpick+nalt-1),span::all);
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(nthreads)
       for (int ir = 0; ir <R; ++ir){
         auto& rng = rngs[ir];
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-4));
         double gamma    = exp(theta(p-2));
         double E        = exp(theta(p-1));
         double sigma    = exp(theta(p-3));
         arma::vec taui  = tauDraw.slice(ir).col(n);
         
         //compute psi
         arma::vec psi = exp(Atask*beta + sigma*rng.randn_vec(nalt)); 
         
         //screen
         psi.elem(find((Aftask*taui)>0.01))*=0;
         psi.elem(find((prcs>exp(  tau_pr_Draw(n,ir)  ))))*=0;
         
         //find opt demand
         arma::vec dem = vd_demand(psi, gamma, E, prcs);
         demcontainer.col(ir)=dem;
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }   
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }
 // ------------- - - - - - - - -
 // conjunctive volumetric - EV1 error
 // ------------- - - - - - - - - 
 // screening includes screening on price tags
 
 
 //[[Rcpp::export]]
 arma::field<arma::vec> des_ev_dem_vdm_screenpr(vec const& PP,
                                                mat const& AA,
                                                mat const& AAf,
                                                uvec const& nalts,
                                                uvec const& tlens,
                                                ivec const& ntasks,  
                                                ivec const& xfr,
                                                ivec const& xto,  
                                                ivec const& lfr,  
                                                ivec const& lto,
                                                cube const& thetaDraw,
                                                cube const& tauDraw, 
                                                mat const& tau_pr_Draw,
                                                int cores=1){
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   auto rngs = ec_fast::make_indexed_rngs(R);
   [[maybe_unused]] const int nthreads = std::max(1, cores);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     uvec const& nalts_i=nalts.subvec(lfr(n),lto(n));
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts_i(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs= PP(span(xpick,xpick+nalt-1));
       arma::mat Atask = AA(span(xpick,xpick+nalt-1),span::all);
       arma::mat Aftask = AAf(span(xpick,xpick+nalt-1),span::all);
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(nthreads)
       for (int ir = 0; ir <R; ++ir){
         auto& rng = rngs[ir];
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-4));
         double gamma    = exp(theta(p-2));
         double E        = exp(theta(p-1));
         double sigma    = exp(theta(p-3));
         arma::vec taui  = tauDraw.slice(ir).col(n);
         
         //compute psi
         arma::vec psi = exp(Atask*beta + rng.revd0_vec(nalt, sigma));
         
         //screen
         psi.elem(find((Aftask*taui)>0.01))*=0;
         psi.elem(find((prcs>exp(  tau_pr_Draw(n,ir)  ))))*=0;
         
         //find opt demand
         arma::vec dem = vd_demand(psi, gamma, E, prcs);
         demcontainer.col(ir)=dem;
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }   
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }
 
// ------------- - - - - - - - -
// conjunctive volumetric - error argument
// ------------- - - - - - - - - 


 //[[Rcpp::export]]
 arma::field<arma::vec> der_dem_vdm_screenpr(vec const& PP,
                                             mat const& AA,
                                             mat const& AAf,
                                             uvec const& nalts,
                                             uvec const& tlens,
                                             ivec const& ntasks,  
                                             ivec const& xfr,
                                             ivec const& xto,  
                                             ivec const& lfr,  
                                             ivec const& lto,
                                             cube const& thetaDraw,
                                             cube const& tauDraw,
                                             mat const& tau_pr_Draw,
                                             mat const& epsilon,
                                             int cores=1){
   
   // vdsr2dem
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     uvec const& nalts_i=nalts.subvec(lfr(n),lto(n));
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts_i(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs= PP(span(xpick,xpick+nalt-1));
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(cores)
       for (int ir = 0; ir <R; ++ir){
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-4));
         double gamma    = exp(theta(p-2));
         double E        = exp(theta(p-1));
         double sigma    = exp(theta(p-3));
         arma::vec taui  = tauDraw.slice(ir).col(n);
         
         //compute psi
         arma::vec psi = exp(AA(span(xpick,xpick+nalt-1),span::all)*beta +
           sigma*epsilon(span(xpick,xpick+nalt-1), ir) ); 
         
         //screen
         psi.elem(find((AAf(span(xpick,xpick+nalt-1),span::all)*taui)>0.01))*=0;
         psi.elem(find((prcs>exp(  tau_pr_Draw(n,ir)  ))))*=0;
         
         //find opt demand
         arma::vec dem = vd_demand(psi, gamma, E, prcs);
         demcontainer.col(ir)=dem;
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }   
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }


// ******************************************* -------------------
// with set size variation
// ******************************************* -------------------


// ------------- - - - - - - - -
// standard volumetric - setsize - EV error
// ------------- - - - - - - - - 


 //[[Rcpp::export]]
 arma::field<arma::vec> des_dem_vdm_ss(vec const& PP,
                                       mat const& AA,
                                       uvec const& nalts,
                                       ivec const& ntasks,  
                                       ivec const& xfr,
                                       ivec const& xto,  
                                       ivec const& lfr,  
                                       ivec const& lto,
                                       ivec const& tlens,
                                       cube const& thetaDraw, 
                                       int cores=1){
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = xfr.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   auto rngs = ec_fast::make_indexed_rngs(R);
   [[maybe_unused]] const int nthreads = std::max(1, cores);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     uvec const& nalts_i=nalts.subvec(lfr(n),lto(n));
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts_i(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs= PP(span(xpick,xpick+nalt-1));
       arma::mat Atask = AA(span(xpick,xpick+nalt-1),span::all);
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(nthreads)
       for (int ir = 0; ir <R; ++ir){
         auto& rng = rngs[ir];
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-5));
         
         double E        = exp(theta(p-1));
         double gamma    = exp(theta(p-2));
         double sigma    = exp(theta(p-3));
         double xi       = exp(theta(p-4));
         
         
         //compute psi
         arma::vec psi = exp(Atask*beta + rng.revd0_vec(nalt, sigma) - log(nalt*xi+1)); 
         
         
         //find opt demand
         arma::vec dem = vd_demand(psi, gamma, E, prcs);
         demcontainer.col(ir)=dem;
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }  
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }







// ------------- - - - - - - - -
// standard volumetric - setsize - error argument
// ------------- - - - - - - - - 


 //[[Rcpp::export]]
 arma::field<arma::vec> der_dem_vdm_ss(vec const& PP,
                                       mat const& AA,
                                       uvec const& nalts,
                                       ivec const& ntasks,  
                                       ivec const& xfr,
                                       ivec const& xto,  
                                       ivec const& lfr,  
                                       ivec const& lto,
                                       uvec const& tlens,
                                       cube const& thetaDraw, 
                                       mat const& epsilon,
                                       int cores=1){
   // vd2dem3
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     uvec const& nalts_i=nalts.subvec(lfr(n),lto(n));
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts_i(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs= PP(span(xpick,xpick+nalt-1));
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(cores)
       for (int ir = 0; ir <R; ++ir){
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-5));
         
         double E        = exp(theta(p-1));
         double gamma    = exp(theta(p-2));
         double sigma    = exp(theta(p-3));
         double xi       = exp(theta(p-4));
         
         
         //compute psi
         arma::vec psi = exp(AA(span(xpick,xpick+nalt-1),span::all)*beta +
           sigma*epsilon(span(xpick,xpick+nalt-1), ir) - log(nalt*xi+1) ); 
         
         
         //find opt demand
         arma::vec dem = vd_demand(psi, gamma, E, prcs);
         demcontainer.col(ir)=dem;
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }   
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }



// ------------- - - - - - - - -
// standard volumetric - setsize quadratic - EVerror 
// ------------- - - - - - - - - 


 //[[Rcpp::export]]
 arma::field<arma::vec> des_dem_vdm_ssq(vec const& PP,
                                        mat const& AA,
                                        uvec const& nalts,
                                        vec const& sumpxs,  
                                        ivec const& ntasks,  
                                        ivec const& xfr,
                                        ivec const& xto,  
                                        ivec const& lfr,  
                                        ivec const& lto,
                                        ivec const& tlens,
                                        cube const& thetaDraw, 
                                        int cores=1){
   // vd2Qdem3
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   auto rngs = ec_fast::make_indexed_rngs(R);
   [[maybe_unused]] const int nthreads = std::max(1, cores);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     uvec const& nalts_i=nalts.subvec(lfr(n),lto(n));
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts_i(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs= PP(span(xpick,xpick+nalt-1));
       arma::mat Atask = AA(span(xpick,xpick+nalt-1),span::all);
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(nthreads)
       for (int ir = 0; ir <R; ++ir){
         auto& rng = rngs[ir];
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-6));
         
         double E        = exp(theta(p-1));
         double gamma    = exp(theta(p-2));
         double sigma    = exp(theta(p-3));
         double xi       = exp(theta(p-4));
         double tau      = exp(theta(p-5));
         
         
         //compute psi
         arma::vec psi = exp(Atask*beta + rng.revd0_vec(nalt, sigma) -
           log(nalt*xi+1+tau*(nalt*nalt)) ); 
         
         //find opt demand
         arma::vec dem = vd_demand(psi, gamma, E, prcs);
         demcontainer.col(ir)=dem;
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }   
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }


// ------------- - - - - - - - -
// standard volumetric - setsize quadratic - error argument
// ------------- - - - - - - - - 


 //[[Rcpp::export]]
 arma::field<arma::vec> der_dem_vdm_ssq(vec const& PP,
                                        mat const& AA,
                                        uvec const& nalts,
                                        uvec const& xlens,  
                                        uvec const& tlens,
                                        ivec const& ntasks,  
                                        ivec const& xfr,
                                        ivec const& xto,  
                                        ivec const& lfr,  
                                        ivec const& lto,
                                        cube const& thetaDraw, 
                                        mat const& epsilon,
                                        int cores=1){
   // vd2Qdem3
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     uvec const& nalts_i=nalts.subvec(lfr(n),lto(n));
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts_i(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs= PP(span(xpick,xpick+nalt-1));
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(cores)
       for (int ir = 0; ir <R; ++ir){
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-6));
         
         double E      = exp(theta(p-1));
         double gamma    = exp(theta(p-2));
         double sigma    = exp(theta(p-3));
         double xi       = exp(theta(p-4));
         double tau       = exp(theta(p-5));
         
         
         //compute psi
         arma::vec psi = exp(AA(span(xpick,xpick+nalt-1),span::all)*beta +
           sigma*epsilon(span(xpick,xpick+nalt-1), ir) - 
           log(nalt*xi+1+tau*(nalt*nalt)) ); 
         //revd0(nalt, sigma)
         
         //find opt demand
         arma::vec dem = vd_demand(psi, gamma, E, prcs);
         demcontainer.col(ir)=dem;
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }  
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }




// ------------- - - - - - - - -
// Screening probabilities (w/o price)
// ------------- - - - - - - - - 


 //[[Rcpp::export]]
 arma::field<arma::vec> ec_screen_prob_cpp( vec const& PP,
                                            mat const& AA,
                                            mat const& AAf,
                                            uvec const& nalts,
                                            uvec const& tlens,
                                            ivec const& ntasks,  
                                            ivec const& xfr,
                                            ivec const& xto,  
                                            ivec const& lfr,  
                                            ivec const& lto,
                                            cube const& thetaDraw,
                                            cube const& tauDraw, 
                                            int cores=1){
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   //int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     uvec const& nalts_i=nalts.subvec(lfr(n),lto(n));
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts_i(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(cores)
       for (int ir = 0; ir <R; ++ir){
         arma::vec pr(nalt, fill::zeros);
         arma::vec taui  = tauDraw.slice(ir).col(n);
         
         pr.elem(find((AAf(span(xpick,xpick+nalt-1),span::all)*taui)>0.01))+=1;
         demcontainer.col(ir)=pr;
       }
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }   
       
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }


// ------------- - - - - - - - -
// Screening probabilities (w/ price)
// ------------- - - - - - - - - 


 //[[Rcpp::export]]
 arma::field<arma::vec> ec_screenpr_prob_cpp( vec const& PP,
                                              mat const& AA,
                                              mat const& AAf,
                                              uvec const& nalts,
                                              uvec const& tlens,
                                              ivec const& ntasks,  
                                              ivec const& xfr,
                                              ivec const& xto,  
                                              ivec const& lfr,  
                                              ivec const& lto,
                                              cube const& thetaDraw,
                                              cube const& tauDraw, 
                                              mat const& tau_pr_Draw,
                                              int cores=1){
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   //int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     uvec const& nalts_i=nalts.subvec(lfr(n),lto(n));
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts_i(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs = PP(span(xpick,xpick+nalt-1));
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(cores)
       for (int ir = 0; ir <R; ++ir){
         
         arma::vec pr(nalt);
         pr.fill(0);
         arma::vec taui  = tauDraw.slice(ir).col(n);
         
         pr.elem(find((AAf(span(xpick,xpick+nalt-1),span::all)*taui)>0.01))+=1;
         pr.elem(find((prcs>exp(  tau_pr_Draw(n,ir)  ))))+=1;
         pr.elem(find((prcs>exp(  tau_pr_Draw(n,ir)  ))))=sign(pr.elem(find((prcs>exp(  tau_pr_Draw(n,ir)  )))));
         
         demcontainer.col(ir)=pr;
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       }
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }


















///////////////////////////////////////////////
// Discrete Demand - Screening w/price
///////////////////////////////////////////////



 // [[Rcpp::export]]
 double ddlpr(arma::vec const& theta, 
              double tau_pr,
              arma::uvec const& nalts,
              arma::vec const& X, 
              arma::vec const& P, 
              arma::mat const& A, 
              int ntask, 
              int p ){
   
   //para
   arma::vec beta = theta(arma::span(0,p-2));
   double beta_p  = exp(theta(p-1));
   
   //init ll
   double ll=0;
   int xpicker = 0;
   
   //task level
   for(int tt=0; tt<ntask; tt++){
     int nalt = nalts(tt);
     double denom=1;
     double aby=0;
     
     //alternative level
     for(int kk=0; kk<nalt; kk++){
       
       double x = X(xpicker);
       double p = P(xpicker);
       double ab = as_scalar(A.row(xpicker)*beta);
       ab+=(-beta_p*p);
       
       //screening
       if(p<=exp(tau_pr)){
         denom+=exp(ab);
       }
       
       //chosen product
       if(x>0){
         aby+=ab;
       }
       
       xpicker+=1; //move up index for X,A,P
     }
     
     //add to LL
     ll+=(aby-log(denom));
   }
   return(ll);
 }











// [[Rcpp::export]]
List loop_ddpr_RWMH(vec const& XX,
                    vec const& PP,
                    mat const& AA,
                    uvec const& nalts,
                    ivec const& ntasks,
                    ivec const& xfr,
                    ivec const& xto,
                    ivec const& lfr,
                    ivec const& lto,
                    int p, int N,
                    int R, int keep,
                    mat const& Bbar, mat const& A, double nu, mat const& V,
                    int tuneinterval = 30, double steptunestart = 0.5, int tunelength = 10000, int tunestart = 500,
                    int progressinterval = 100, int cores = 1,
                    std::string sampler = "rwmh") {
  return ec_fast::run_dd_mcmc<false, true>(
    XX, PP, AA, nullptr, nullptr, nalts, ntasks, xfr, xto, lfr, lto,
    p, N, R, keep, Bbar, A, nu, V,
    tuneinterval, steptunestart, tunelength, tunestart,
    progressinterval, cores, ec_fast::parse_sampler(sampler));
}
















///////////////////
///////////////////



//price screening only


 //[[Rcpp::export]]
 arma::field<arma::vec> ddprdem(vec const& PP,
                                mat const& AA,
                                uvec const& nalts,
                                uvec const& tlens,
                                ivec const& ntasks,  
                                ivec const& xfr,
                                ivec const& xto,  
                                ivec const& lfr,  
                                ivec const& lto,
                                cube const& thetaDraw,
                                mat const& tau_pr_Draw,
                                int cores=1){
   
   //dimensions
   int R=thetaDraw.n_slices;
   int xdim = PP.n_rows;
   int N = tlens.n_elem;
   int p = thetaDraw.n_rows;
   
   //output init
   arma::field<arma::vec>XdL(xdim);
   auto rngs = ec_fast::make_indexed_rngs(R);
   [[maybe_unused]] const int nthreads = std::max(1, cores);
   
   //start timer
   startTimer();
   
   //resp-level
   for(int n=0; n<N; n++){
     infoTimer(n,N);
     
     int ntask = tlens(n);
     int xpick = xfr(n);
     
     //task-level
     for(int tt=0; tt<ntask; tt++){
       Rcpp::checkUserInterrupt();
       
       int nalt = nalts(tt);
       
       //temp storage
       mat demcontainer(nalt,R, fill::zeros);
       
       arma::vec prcs = PP(span(xpick,xpick+nalt-1));
       arma::mat Atask = AA(span(xpick,xpick+nalt-1),span::all);
       
       //draw-level
#pragma omp parallel for schedule(static) num_threads(nthreads)
       for (int ir = 0; ir <R; ++ir){
         auto& rng = rngs[ir];
         
         //paras
         arma::vec theta = thetaDraw.slice(ir).col(n);
         arma::vec beta  = theta(arma::span(0,p-2));
         double beta_p = exp(theta(p-1));
         arma::vec ab = Atask*beta - prcs*beta_p;
         arma::vec eab = exp(ab);
         arma::vec pr = eab/(1.0+sum(eab));
         
         pr.elem(find((prcs>exp(  tau_pr_Draw(n,ir)  ))))*=0;
         
         //multinomial draw
         int pick_draw = rng.rmuno2(pr);
         
         //if not outside good, choose inside good
         if(pick_draw!=nalt){
           demcontainer(pick_draw,ir)=1;
         }
         
       }
       
       for(int k=0; k<nalt; k++){
         XdL(k+xpick)=trans(demcontainer.row(k));
       } 
       xpick+=nalt;
     }
     
   }
   return(XdL);
 }


// ---------------------------------------------------------------------------
// Internal test helpers for verifying analytical gradients and cached 1D
// budget likelihood evaluations (not exported in NAMESPACE).
// ---------------------------------------------------------------------------

// [[Rcpp::export]]
Rcpp::List ec_test_ll_grad(std::string const& model,
                           arma::vec const& theta,
                           arma::vec const& XX,
                           arma::vec const& PP,
                           arma::mat const& AA,
                           arma::mat const& AAf,
                           arma::ivec const& taui,
                           double tau_pr,
                           arma::uvec const& nalts,
                           arma::vec const& sumpxs,
                           int ntask) {
  const int p = static_cast<int>(theta.n_elem);
  const int n_obs = static_cast<int>(XX.n_elem);
  arma::ivec ntasks(1); ntasks(0) = ntask;
  arma::ivec xfr(1);    xfr(0) = 0;
  arma::ivec xto(1);    xto(0) = n_obs - 1;
  arma::ivec lfr(1);    lfr(0) = 0;
  arma::ivec lto(1);    lto(0) = ntask - 1;

  const bool is_vd = (model.rfind("vd", 0) == 0);
  const bool has_af = (AAf.n_rows == static_cast<arma::uword>(n_obs) && AAf.n_cols > 0);
  ec_fast::RespDataset ds;
  ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, 1,
           is_vd ? &sumpxs : nullptr, has_af ? &AAf : nullptr, is_vd, 0.0);
  ec_fast::RespData const& d = ds.resp[0];
  arma::vec grad(p, arma::fill::zeros);
  double ll = -std::numeric_limits<double>::infinity();
  int const* tau_p = taui.memptr();
  const double max_p = std::exp(tau_pr);

  if (model == "dd") {
    ll = ec_fast::dd_ll_grad_core(theta.memptr(), d, p, grad.memptr(), [](int) noexcept { return true; });
  } else if (model == "dd_sr") {
    ll = ec_fast::dd_ll_grad_core(theta.memptr(), d, p, grad.memptr(),
                                  [tau_p, &d](int xp) noexcept { return !d.is_screened(xp, tau_p); });
  } else if (model == "dd_srpr") {
    ll = ec_fast::dd_ll_grad_core(theta.memptr(), d, p, grad.memptr(), [tau_p, max_p, &d](int xp) noexcept {
      return (d.P[xp] <= max_p) && !d.is_screened(xp, tau_p);
    });
  } else if (model == "vd_e") {
    ll = ec_fast::vd_ll_grad_core<true, 0>(theta.memptr(), d, p, grad.memptr(), nullptr,
                                           [](int) noexcept { return true; });
  } else if (model == "vd_n") {
    ll = ec_fast::vd_ll_grad_core<false, 0>(theta.memptr(), d, p, grad.memptr(), nullptr,
                                            [](int) noexcept { return true; });
  } else if (model == "vd_sr_e") {
    ll = ec_fast::vd_ll_grad_core<true, 0>(theta.memptr(), d, p, grad.memptr(), nullptr,
                                           [tau_p, &d](int xp) noexcept { return !d.is_screened(xp, tau_p); });
  } else if (model == "vd_sr_n") {
    ll = ec_fast::vd_ll_grad_core<false, 0>(theta.memptr(), d, p, grad.memptr(), nullptr,
                                            [tau_p, &d](int xp) noexcept { return !d.is_screened(xp, tau_p); });
  } else if (model == "vd_srpr_e") {
    ll = ec_fast::vd_ll_grad_core<true, 0>(theta.memptr(), d, p, grad.memptr(), nullptr,
                                           [tau_p, max_p, &d](int xp) noexcept {
                                             return (d.P[xp] <= max_p) && !d.is_screened(xp, tau_p);
                                           });
  } else if (model == "vd_srpr_n") {
    ll = ec_fast::vd_ll_grad_core<false, 0>(theta.memptr(), d, p, grad.memptr(), nullptr,
                                            [tau_p, max_p, &d](int xp) noexcept {
                                              return (d.P[xp] <= max_p) && !d.is_screened(xp, tau_p);
                                            });
  } else if (model == "vd_ss") {
    ll = ec_fast::vd_ll_grad_core<true, 1>(theta.memptr(), d, p, grad.memptr(), nullptr,
                                           [](int) noexcept { return true; });
  } else if (model == "vd_ssq") {
    ll = ec_fast::vd_ll_grad_core<true, 2>(theta.memptr(), d, p, grad.memptr(), nullptr,
                                           [](int) noexcept { return true; });
  } else {
    Rcpp::stop("Unknown model in ec_test_ll_grad: " + model);
  }
  return Rcpp::List::create(Rcpp::Named("ll") = ll, Rcpp::Named("grad") = grad);
}

// [[Rcpp::export]]
Rcpp::List ec_test_vd_bud1d(std::string const& model,
                            arma::vec const& theta,
                            double logE_new,
                            arma::vec const& XX,
                            arma::vec const& PP,
                            arma::mat const& AA,
                            arma::mat const& AAf,
                            arma::ivec const& taui,
                            double tau_pr,
                            arma::uvec const& nalts,
                            arma::vec const& sumpxs,
                            int ntask) {
  const int p = static_cast<int>(theta.n_elem);
  const int n_obs = static_cast<int>(XX.n_elem);
  arma::ivec ntasks(1); ntasks(0) = ntask;
  arma::ivec xfr(1);    xfr(0) = 0;
  arma::ivec xto(1);    xto(0) = n_obs - 1;
  arma::ivec lfr(1);    lfr(0) = 0;
  arma::ivec lto(1);    lto(0) = ntask - 1;

  const bool has_af = (AAf.n_rows == static_cast<arma::uword>(n_obs) && AAf.n_cols > 0);
  ec_fast::RespDataset ds;
  ds.build(XX, PP, AA, nalts, ntasks, xfr, xto, lfr, lto, 1,
           &sumpxs, has_af ? &AAf : nullptr, true, 0.0);
  ec_fast::RespData const& d = ds.resp[0];
  arma::vec grad(p, arma::fill::zeros);
  int const* tau_p = taui.memptr();
  const double max_p = std::exp(tau_pr);
  const double inv_sigma = std::exp(-theta(p - 3));
  const bool is_ev1 = (model == "vd_e" || model == "vd_srpr_e" || model == "vd_ss" || model == "vd_ssq");

  ec_fast::VDBudStats st;
  st.resize(d.n_task, d.n_obs, is_ev1);
  double ll_old = 0.0, ll_new = 0.0;
  arma::vec th_new = theta;
  th_new(p - 1) = logE_new;

  if (model == "vd_e") {
    ll_old = ec_fast::vd_ll_grad_core<true, 0>(theta.memptr(), d, p, grad.memptr(), &st, [](int) noexcept { return true; });
    ll_new = ec_fast::vdl_e_fast(th_new.memptr(), d, p);
  } else if (model == "vd_n") {
    ll_old = ec_fast::vd_ll_grad_core<false, 0>(theta.memptr(), d, p, grad.memptr(), &st, [](int) noexcept { return true; });
    ll_new = ec_fast::vdl_n_fast(th_new.memptr(), d, p);
  } else if (model == "vd_srpr_e") {
    auto pred = [tau_p, max_p, &d](int xp) noexcept { return (d.P[xp] <= max_p) && !d.is_screened(xp, tau_p); };
    ll_old = ec_fast::vd_ll_grad_core<true, 0>(theta.memptr(), d, p, grad.memptr(), &st, pred);
    ll_new = ec_fast::vdl_srpr_e_fast(th_new.memptr(), tau_p, tau_pr, d, p);
  } else if (model == "vd_srpr_n") {
    auto pred = [tau_p, max_p, &d](int xp) noexcept { return (d.P[xp] <= max_p) && !d.is_screened(xp, tau_p); };
    ll_old = ec_fast::vd_ll_grad_core<false, 0>(theta.memptr(), d, p, grad.memptr(), &st, pred);
    ll_new = ec_fast::vdl_srpr_n_fast(th_new.memptr(), tau_p, tau_pr, d, p);
  } else if (model == "vd_ss") {
    ll_old = ec_fast::vd_ll_grad_core<true, 1>(theta.memptr(), d, p, grad.memptr(), &st, [](int) noexcept { return true; });
    ll_new = ec_fast::vdl_ss_fast(th_new.memptr(), d, p);
  } else if (model == "vd_ssq") {
    ll_old = ec_fast::vd_ll_grad_core<true, 2>(theta.memptr(), d, p, grad.memptr(), &st, [](int) noexcept { return true; });
    ll_new = ec_fast::vdl_ssQ_fast(th_new.memptr(), d, p);
  } else {
    Rcpp::stop("Unknown model in ec_test_vd_bud1d: " + model);
  }

  const double f_old = is_ev1
      ? ec_fast::eval_vd_1d_bud<true>(theta(p - 1), inv_sigma, d, st)
      : ec_fast::eval_vd_1d_bud<false>(theta(p - 1), inv_sigma, d, st);
  const double f_new = is_ev1
      ? ec_fast::eval_vd_1d_bud<true>(logE_new, inv_sigma, d, st)
      : ec_fast::eval_vd_1d_bud<false>(logE_new, inv_sigma, d, st);

  return Rcpp::List::create(
      Rcpp::Named("df_cached") = f_new - f_old,
      Rcpp::Named("dll_full")  = ll_new - ll_old);
}
