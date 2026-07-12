// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
using namespace Rcpp;
using Eigen::MatrixXd; using Eigen::VectorXd;

inline double log1pexp(double x) { return x>0 ? x+std::log1p(std::exp(-x)) : std::log1p(std::exp(x)); }
inline double bern_logp(int child, int parent, double lambda1, double lambda2) {
  double eta=parent ? lambda1 : lambda2;
  return child*eta-log1pexp(eta);
}
inline double gene_transition_logodds(const IntegerMatrix& G, int j, int k,
                                      double lambda1, double lambda2) {
  int p=G.nrow(); double one=0, zero=0;
  if(j>0) {
    int prev=G(j-1,k);
    one+=bern_logp(1,prev,lambda1,lambda2);
    zero+=bern_logp(0,prev,lambda1,lambda2);
  }
  if(j<p-1) {
    int next=G(j+1,k);
    one+=bern_logp(next,1,lambda1,lambda2);
    zero+=bern_logp(next,0,lambda1,lambda2);
  }
  return one-zero;
}
inline double combined_mrf_logodds(const IntegerMatrix& G, const NumericMatrix& T,
                                   const NumericVector& alpha, int j, int k,
                                   double lambda1, double lambda2, bool dependency) {
  int K=G.ncol();
  double eta=alpha[k];
  if(dependency) eta+=gene_transition_logodds(G,j,k,lambda1,lambda2);
  for(int l=0;l<K;l++) if(l!=k) eta+=T(k,l)*G(j,l);
  return eta;
}

double column_mrf_logprior(const IntegerMatrix& G, const NumericMatrix& T,
                           const NumericVector& alpha, int k,
                           double lambda1, double lambda2, bool dependency) {
  int p=G.nrow(), K=G.ncol(); double out=0;
  for(int j=0;j<p;j++) {
    out+=alpha[k]*G(j,k);
    for(int l=0;l<K;l++) if(l!=k) out+=T(k,l)*G(j,k)*G(j,l);
    if(dependency && j>0) out+=bern_logp(G(j,k),G(j-1,k),lambda1,lambda2);
  }
  return out;
}

inline int move_count(int n1, int p) {
  int n0=p-n1, m=0; if(n0>0) m++; if(n1>0) m++; if(n0>0 && n1>0) m++; return m;
}

// Collapsed Gaussian latent-probit likelihood with coefficients integrated out.
double collapsed_lm(const NumericMatrix& X, const NumericVector& y,
                    const IntegerVector& g, double tau, double intvar) {
  int n=X.nrow(), p=X.ncol(), q=1; for(int j=0;j<p;j++) q+=g[j];
  MatrixXd D(n,q); D.col(0).setOnes(); int c=1;
  for(int j=0;j<p;j++) if(g[j]) { for(int i=0;i<n;i++) D(i,c)=X(i,j); c++; }
  VectorXd yy(n); double yty=0; for(int i=0;i<n;i++){ yy[i]=y[i]; yty+=y[i]*y[i]; }
  MatrixXd A=D.transpose()*D; A(0,0)+=1.0/intvar;
  for(int j=1;j<q;j++) A(j,j)+=1.0/tau;
  Eigen::LLT<MatrixXd> llt(A); if(llt.info()!=Eigen::Success) return R_NegInf;
  VectorXd rhs=D.transpose()*yy, m=llt.solve(rhs);
  double logdetA=2.0*llt.matrixL().toDenseMatrix().diagonal().array().log().sum();
  double logdetV=std::log(intvar)+(q-1)*std::log(tau);
  return -.5*n*std::log(2*M_PI)-.5*logdetV-.5*logdetA-.5*(yty-rhs.dot(m));
}

// [[Rcpp::export]]
double cpp_mrf_log_pseudolik(IntegerMatrix G, NumericMatrix T, NumericVector alpha,
                             NumericVector lambda1, NumericVector lambda2, bool dependency) {
  int p=G.nrow(), K=G.ncol(); double out=0;
  for(int j=0;j<p;j++) for(int k=0;k<K;k++) {
    double eta=combined_mrf_logodds(G,T,alpha,j,k,lambda1[k],lambda2[k],dependency);
    out+=G(j,k)*eta-log1pexp(eta);
  } return out;
}

// [[Rcpp::export]]
List cpp_probit_sweep(List XL, List YL, NumericMatrix beta,
                   IntegerMatrix G, NumericVector intercept,
                   NumericMatrix Theta, NumericVector alpha, double tau,
                   double intvar,
                   NumericVector lambda1, NumericVector lambda2,
                   bool dependency, bool stochastic_search) {
  int K=XL.size(), p=beta.nrow();
  for(int k=0;k<K;k++) {
    NumericMatrix X=XL[k]; IntegerVector y=YL[k]; int n=X.nrow();
    NumericVector z(n);
    // Albert-Chib latent-normal augmentation for binary probit regression.
    for(int i=0;i<n;i++) {
      double mu=intercept[k]; for(int j=0;j<p;j++) mu+=X(i,j)*beta(j,k);
      double p0=R::pnorm(-mu,0,1,1,0), u;
      if(y[i]) u=p0+(1-p0)*R::runif(0,1); else u=p0*R::runif(0,1);
      u=std::max(1e-12,std::min(1.0-1e-12,u)); z[i]=mu+R::qnorm(u,0,1,1,0);
    }
    IntegerVector g(p); for(int j=0;j<p;j++) g[j]=G(j,k);
    if(stochastic_search) {
      // MC3 model-space search with add, delete, and switch moves.
      double lm=collapsed_lm(X,z,g,tau,intvar);
      double lp=column_mrf_logprior(G,Theta,alpha,k,lambda1[k],lambda2[k],dependency);
      {
        std::vector<int> on, off;
        for(int j=0;j<p;j++) (g[j] ? on : off).push_back(j);
        int n1=on.size(), n0=off.size(), nm=move_count(n1,p);
        std::vector<int> moves; if(n0) moves.push_back(0); if(n1) moves.push_back(1);
        if(n0 && n1) moves.push_back(2); // 0 add, 1 delete, 2 switch
        int move=moves[std::min((int)moves.size()-1,(int)std::floor(R::runif(0,moves.size())))];
        IntegerVector gp=clone(g); double logqf=-std::log((double)nm); int n1p=n1;
        if(move==0) { int h=std::floor(R::runif(0,n0)); gp[off[h]]=1; logqf-=std::log((double)n0); n1p++; }
        else if(move==1) { int h=std::floor(R::runif(0,n1)); gp[on[h]]=0; logqf-=std::log((double)n1); n1p--; }
        else { int a=std::floor(R::runif(0,n1)), b=std::floor(R::runif(0,n0)); gp[on[a]]=0; gp[off[b]]=1; logqf-=std::log((double)n1*n0); }
        int n0p=p-n1p, nmp=move_count(n1p,p); double logqr=-std::log((double)nmp);
        if(move==0) logqr-=std::log((double)n1p);
        else if(move==1) logqr-=std::log((double)n0p);
        else logqr-=std::log((double)n1p*n0p);
        for(int j=0;j<p;j++) G(j,k)=gp[j];
        double lmp=collapsed_lm(X,z,gp,tau,intvar);
        double lpp=column_mrf_logprior(G,Theta,alpha,k,lambda1[k],lambda2[k],dependency);
        if(std::log(R::runif(0,1)) < lmp-lm+lpp-lp+logqr-logqf) { g=gp; lm=lmp; lp=lpp; }
        else for(int j=0;j<p;j++) G(j,k)=g[j];
      }
    } else {
      // Coordinate-wise collapsed Gibbs update retained as an option.
      for(int j=0;j<p;j++) {
        g[j]=0; double l0=collapsed_lm(X,z,g,tau,intvar);
        g[j]=1; double l1=collapsed_lm(X,z,g,tau,intvar);
        double eta=combined_mrf_logodds(G,Theta,alpha,j,k,lambda1[k],lambda2[k],dependency);
        double lr=std::max(-35.0,std::min(35.0,l1-l0+eta));
        g[j]=(R::runif(0,1)<1.0/(1.0+std::exp(-lr))); G(j,k)=g[j];
      }
    }
    // Draw coefficients separately after selection; probit residual variance is one.
    int q=1; for(int j=0;j<p;j++) q+=g[j]; MatrixXd D(n,q); D.col(0).setOnes();
    std::vector<int> active; int c=1;
    for(int j=0;j<p;j++) if(g[j]) { active.push_back(j); for(int i=0;i<n;i++) D(i,c)=X(i,j); c++; }
    VectorXd yy(n); for(int i=0;i<n;i++) yy[i]=z[i];
    MatrixXd A=D.transpose()*D; A(0,0)+=1.0/intvar; for(int j=1;j<q;j++) A(j,j)+=1.0/tau;
    Eigen::LLT<MatrixXd> llt(A); VectorXd rhs=D.transpose()*yy, m=llt.solve(rhs);
    VectorXd e(q); for(int j=0;j<q;j++) e[j]=R::rnorm(0,1);
    VectorXd draw=m+llt.matrixU().solve(e);
    intercept[k]=draw[0]; for(int j=0;j<p;j++) beta(j,k)=0.0;
    for(size_t h=0;h<active.size();h++) beta(active[h],k)=draw[h+1];
  }
  return List::create(_["beta"]=beta,_["gamma"]=G,_["intercept"]=intercept);
}
