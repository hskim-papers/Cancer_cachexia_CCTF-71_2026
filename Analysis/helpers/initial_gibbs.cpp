// BayesPrism initial Gibbs sampler, C++ translation of sample.Z.theta_n.
// Date:2026-10-11. GPL-3.0-or-later.
// Original model and R sampler: Tinyi Chu / Danko Lab, BayesPrism (GPL-2|GPL-3).
// Pinned upstream commit recorded in BayesPrism_commit.json.
// No reference update. Uses R's RNG, multinomial and gamma implementations.
#include <Rcpp.h>
#include <vector>
#include <cmath>
using namespace Rcpp;
// [[Rcpp::export]]
List initial_gibbs_cpp(NumericVector x, NumericMatrix phi,
                      int chain_length=1000, int burn_in=500,
                      int thinning=2, double alpha=1.0) {
 const int K=phi.nrow(), G=phi.ncol();
 if(x.size()!=G || K<2 || chain_length<=burn_in || burn_in<1 || thinning<1)
   stop("Invalid sampler dimensions or controls");
 std::vector<double> theta(K,1.0/K), prob(K), theta_sum(K,0.0), theta2_sum(K,0.0);
 std::vector<int> draw(K);
 NumericMatrix zsum(G,K);
 int nretained=0;
 // Official get.gibbs.idx starts at burn_in+1, then every thinning iterations.
 const int last_iter=burn_in+1+((chain_length-burn_in-1)/thinning)*thinning;
 for(int i=1;i<=last_iter;i++) {
  std::vector<double> nk(K,0.0);
  bool retain=i>burn_in && ((i-burn_in-1)%thinning==0);
  for(int g=0;g<G;g++) {
   long double psum=0.0;
   for(int k=0;k<K;k++){prob[k]=phi(k,g)*theta[k];psum+=prob[k];}
   if(psum<=0.0) stop("Zero probability for modeled gene");
   for(int k=0;k<K;k++) prob[k]/=static_cast<double>(psum);
   ::rmultinom(static_cast<int>(x[g]),prob.data(),K,draw.data());
   for(int k=0;k<K;k++) { nk[k]+=draw[k]; if(retain)zsum(g,k)+=draw[k]; }
  }
  long double tsum=0.0;
  for(int k=0;k<K;k++){theta[k]=R::rgamma(nk[k]+alpha,1.0);tsum+=theta[k];}
  for(int k=0;k<K;k++)theta[k]/=static_cast<double>(tsum);
  if(retain){nretained++;for(int k=0;k<K;k++){theta_sum[k]+=theta[k];theta2_sum[k]+=theta[k]*theta[k];}}
  if(i%50==0) checkUserInterrupt();
 }
 NumericVector mean_theta(K),cv(K);
 for(int k=0;k<K;k++){
  mean_theta[k]=theta_sum[k]/nretained;
  cv[k]=sqrt(std::max(0.0,theta2_sum[k]/nretained-mean_theta[k]*mean_theta[k]))/mean_theta[k];
  for(int g=0;g<G;g++)zsum(g,k)/=nretained;
 }
 return List::create(_["Z_n"]=zsum,_["theta_n"]=mean_theta,_["theta.cv_n"]=cv);
}
