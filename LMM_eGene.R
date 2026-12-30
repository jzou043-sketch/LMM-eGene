# LMM-eGene | Profile REML + equal-weight ACAT + BH
# REML and SNP scan share the original X and y summaries (Sections 2.1-2.4).
# Direct Brent search on phi = lambda in [0, 10000], tol=2e-5; no log grid.
# Check zero variance separately. For eligible K also check the pure-K limit.
# reml_status="upper_bound" indicates a constrained finite estimate to review.
# R >= 4.0, Rcpp, RcppEigen and a working C++ build toolchain (Rtools on Windows).
# Install dependencies once: install.packages(c("Rcpp", "RcppEigen"))
# Source this file once. No external .cpp file, plots or automatic file writes.
#
# Y: observations x genes; G: donors x SNPs for subject_ri, otherwise observations x SNPs.
# X: observations x fixed effects, including the intercept. If omitted, use intercept only.
# cis: a named list, one element per gene, containing SNP names or 1-based column indices.
# Example: cis <- split(as.character(map$snp_id), as.character(map$gene_id))
# Row IDs and ordering must agree. For subject_ri use donor IDs matching rownames(G).
# Choose ONE of these calls with your own input matrices:
# fit <- lmm_egene_acat(Y, G, cis, X, random="subject_ri", subject=donor_id)
# fit <- lmm_egene_acat(Y, G, cis, X, random="kinship", K=K)
# fit <- lmm_egene_acat(Y, G, cis, X, random="lowrank", U=U)
# fit$genes gives all gene results; fit$eGenes gives selected gene IDs.
# BH is applied to all genes in ONE call. For chunked input, recompute BH
# on the combined gene_p vector before selecting eGenes.
# Optional reuse across batches in the same R session:
# cache <- lmm_egene_cache(128)  # MiB for additional scan memoization
# fit <- lmm_egene_acat(Y, G, cis, X, random="kinship", K=K, cache=cache)
# Keep the same ordered inputs, varying Y and cis. Drop cache to release the
# retained design and genotype matrices (not counted in the memoization limit).
# Optional: write.csv(fit$genes, "LMM_eGene_results.csv", row.names=FALSE)

if(!requireNamespace("RcppEigen",quietly=TRUE))
  stop("Install RcppEigen with install.packages('RcppEigen') before sourcing this file.")
.acat_backend <- new.env(parent=globalenv())
Rcpp::sourceCpp(code=r"---(// [[Rcpp::plugins(openmp)]]
// [[Rcpp::depends(RcppEigen)]]
// OpenMP owns the gene threads. Avoid nested BLAS-like Eigen workers.
#define EIGEN_DONT_PARALLELIZE
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic ignored "-Wignored-attributes"
#endif
#include <Rcpp.h>
#include <Eigen/Core>
#include <algorithm>
#include <cmath>
#include <vector>
#include <limits>
#include <atomic>
#include <cstdint>
#include <memory>
#include <mutex>
#include <unordered_map>
using namespace Rcpp;
using std::vector;

namespace {
constexpr double inf=std::numeric_limits<double>::infinity();
constexpr double phi_upper=10000.0;

// Bounded Brent minimization. Only local state: safe in each OpenMP worker.
template<class Objective>
double Brent_fmin(double lo,double hi,const Objective& f,double tol){
  const double golden=(3.0-std::sqrt(5.0))/2.0;
  const double rel=std::sqrt(std::numeric_limits<double>::epsilon());
  struct Point { double x,y; };
  auto at=[&](double x){return Point{x,f(x)};};
  Point best=at(lo+golden*(hi-lo)),second=best,third=best;
  double step=0,span=0;
  for(int iter=0;iter<256;++iter){
    const double x=best.x, mid=(lo+hi)/2, eps=tol/3+rel*std::abs(x);
    if(std::max(x-lo,hi-x)<=2*eps)return x;
    // Accept the vertex of the three-point parabola only for a safe, short step.
    bool interpolate=false;
    if(std::abs(span)>eps && std::isfinite(third.y)){
      double u=second.x-x,v=third.x-x;
      double a=u*(third.y-best.y),b=v*(second.y-best.y);
      if(a!=b){
        double shift=(u*a-v*b)/(2*(a-b));
        if(std::abs(shift)<0.5*std::abs(span) && lo<x+shift && x+shift<hi){
          span=step;
          step=(std::min(x+shift-lo,hi-x-shift)<2*eps)?std::copysign(eps,mid-x):shift;
          interpolate=true;
        }
      }
    }
    if(!interpolate){
      span=(x<mid?hi:lo)-x;
      step=golden*span;
    }
    Point trial=at(x+(std::abs(step)>=eps?step:std::copysign(eps,step)));
    if(trial.y<=best.y){
      if(trial.x<x)hi=x;else lo=x;
      third=second;second=best;best=trial;
    }else{
      if(trial.x<x)lo=trial.x;else hi=trial.x;
      if(second.x==x || trial.y<=second.y){
        third=second;second=trial;
      }else if(third.x==x || third.x==second.x || trial.y<=third.y){
        third=trial;
      }
    }
  }
  return std::numeric_limits<double>::quiet_NaN();
}

using ReadArray=Eigen::Map<const Eigen::ArrayXd>;
using WriteArray=Eigen::Map<Eigen::ArrayXd>;
using ReadMatrix=Eigen::Map<const Eigen::MatrixXd>;
using WriteMatrix=Eigen::Map<Eigen::MatrixXd>;
using Rows=Eigen::Matrix<double,Eigen::Dynamic,Eigen::Dynamic,Eigen::RowMajor>;
using ReadRows=Eigen::Map<const Rows>;
inline double dot(const double* a,const double* b,int n){
  return (ReadArray(a,n)*ReadArray(b,n)).sum();
}
// Small row-major Cholesky. Only the lower triangle is read or written.
bool chol(double* M,int n,double* pivots=nullptr){
  Eigen::Map<Rows> L(M,n,n);
  for(int i=0;i<n;i++){
    for(int j=0;j<=i;j++){
      const double a=L(i,j)-L.row(i).head(j).dot(L.row(j).head(j));
      if(i==j){
        if(!(a>0) || !std::isfinite(a))return false;
        if(pivots)pivots[i]=a;
        L(i,j)=std::sqrt(a);
      }else L(i,j)=a/L(j,j);
    }
  }
  return true;
}
inline void forward(const double* L,double* b,int n){
  Eigen::Map<Eigen::VectorXd> rhs(b,n);
  ReadRows(L,n,n).triangularView<Eigen::Lower>().solveInPlace(rhs);
}

// Exact multiplicities of donor counts or kinship eigenvalues, shared by genes.
// No rounding of d. Use the contiguous path when all values are distinct.
struct Spectrum {
  vector<double> values,counts;
  vector<int> index;
  Spectrum(const double* d,int n){
    if(n==0)return;
    std::unordered_map<double,int> ids;
    for(int i=0;i<n;++i){
      const auto entry=ids.emplace(d[i],(int)values.size());
      if(entry.second){values.push_back(d[i]);counts.push_back(0);}
      index.push_back(entry.first->second);
      ++counts[index.back()];
    }
    if((int)values.size()==n){values.clear();counts.clear();index.clear();}
  }
};
struct Input {
  int mode,p,m,r,df;
  const double *x,*y,*d,*xx,*xy,*yy,*gram,*ux,*uy;
};

// REML: unscaled donor sums in RI, Q'X and Q'y in kinship, original axes in Woodbury.
struct Profile {
  const Input& in;
  const Spectrum& spectrum;
  int j;
  vector<double> L,b,weights,wx,wy,C,T,pivots;
  double rss=0;
  Profile(const Input& v,int gene,const Spectrum& spec):in(v),spectrum(spec),j(gene),
    L(v.p*v.p),b(v.p),weights(v.mode==2?0:v.m),wx(weights.size()),wy(weights.size()),
    C(v.r*v.r),T(v.r*(v.p+1)),pivots(v.r+v.p+1){}

  // log|H| and the weights share h_i=1+lambda*d_i.
  double diagonal(double lambda){
    const bool grouped=!spectrum.values.empty();
    const int n=grouped?(int)spectrum.values.size():in.m;
    const ReadArray d(grouped?spectrum.values.data():in.d,n);
    WriteArray h(wx.data(),n);
    if(std::isinf(lambda)){
      // Existing pure-K limit: only null directions in span(X) are completed.
      h=(d>0).select(d,1.);
    }else h=1.+lambda*d;
    if(!(h>0.).all())return inf;
    if(!grouped){
      WriteArray(weights.data(),n)=h.inverse();
      return h.log().sum();
    }
    const double ld=(ReadArray(spectrum.counts.data(),n)*h.log()).sum();
    h=h.inverse();
    if(n==1)WriteArray(weights.data(),in.m).setConstant(h[0]);
    else for(int i=0;i<in.m;++i)weights[i]=h[spectrum.index[i]];
    return ld;
  }
  double eval(double lambda){
    const int p=in.p,m=in.m,r=in.r;
    double ld=0;
    const double* y=in.y+(size_t)m*j;
    std::copy(in.xx,in.xx+p*p,L.begin());
    std::copy(in.xy+p*j,in.xy+p*(j+1),b.begin());
    rss=in.yy[j];
    if(in.mode!=2){
      ld=diagonal(lambda);
      if(!std::isfinite(ld))return inf;
      // Section 2.2: a'b - lambda (S'a)' diag(1/(1+lambda*n_i)) (S'b).
      // Kinship instead accumulates rotated products from zero (Section 2.3).
      const double scale=in.mode==0?-lambda:1.;
      const ReadArray w(weights.data(),m);
      WriteArray(wy.data(),m)=ReadArray(y,m)*w;
      rss+=scale*dot(y,wy.data(),m);
      for(int a=0;a<p;a++){
        const double* xa=in.x+a*m;
        WriteArray(wx.data(),m)=ReadArray(xa,m)*w;
        for(int k=0;k<=a;k++)L[a*p+k]+=scale*dot(wx.data(),in.x+k*m,m);
        b[a]+=scale*dot(xa,wy.data(),m);
      }
    }else{
      // C C' = I + lambda U'U. Each corrected product subtracts
      // <C^-1 sqrt(lambda) U'a, C^-1 sqrt(lambda) U'b>.
      const double root=std::sqrt(lambda);
      WriteMatrix gram(C.data(),r,r);
      gram=lambda*ReadMatrix(in.gram,r,r);
      gram.diagonal().array()+=1.;
      if(!chol(C.data(),r,pivots.data()))return inf;
      for(int a=0;a<=p;a++){
        const double* raw=a==p?in.uy+j*r:in.ux+a*r;
        double* t=T.data()+a*r;
        WriteArray(t,r)=root*ReadArray(raw,r);
        forward(C.data(),t,r);
        if(a<p){
          for(int k=0;k<=a;k++)L[a*p+k]-=dot(t,T.data()+k*r,r);
        }else{
          for(int k=0;k<p;k++)b[k]-=dot(t,T.data()+k*r,r);
          rss-=dot(t,t,r);
        }
      }
    }
    if(!chol(L.data(),p,pivots.data()+r))return inf;
    forward(L.data(),b.data(),p);
    rss-=dot(b.data(),b.data(),p);
    if(!(rss>0))return inf;
    // Batch log pivots (squared Cholesky diagonals) and the residual scale.
    // Sum logs, never form a determinant or a product of pivots.
    pivots[r+p]=rss/in.df;
    WriteArray logs(pivots.data(),r+p+1);
    logs=logs.log();
    return ld+logs.head(r+p).sum()+in.df*logs[r+p];
  }
};

// Solve (L L') x = rhs, including back substitution. No explicit inverse.
inline void solve_system(const double* L,double* rhs,int n){
  forward(L,rhs,n);
  Eigen::Map<Eigen::VectorXd> v(rhs,n);
  ReadRows(L,n,n).transpose().triangularView<Eigen::Upper>().solveInPlace(v);
}

// Bounded, append-only storage for shared SNP columns. Published vectors
// never change. A miss at the memory limit just evaluates the same formula.
struct Budget {
  std::atomic<size_t> left;
  Budget(size_t bytes):left(bytes){}
  bool take(size_t bytes){
    size_t n=left.load();
    while(n>=bytes)if(left.compare_exchange_weak(n,n-bytes))return true;
    return false;
  }
};
struct Columns {
  // Allocate neighboring columns together, without filling unused columns.
  struct Page {
    std::unique_ptr<double[]> data;
    uint64_t ready=0;
  };
  struct Shard {
    std::mutex lock;
    std::unordered_map<int,Page> pages;
  } shards[32];
  template<class Fill>
  const double* get(int k,size_t n,Budget& budget,Fill fill){
    const int span=n<=64?64:(n<=512?8:1);
    const int page=k/span,offset=k%span;
    Shard& part=shards[page%32];
    std::lock_guard<std::mutex> guard(part.lock);
    auto it=part.pages.find(page);
    if(it==part.pages.end()){
      if(!budget.take(128+n*span*sizeof(double)))return nullptr;
      Page block;
      block.data.reset(new double[n*span]);
      it=part.pages.emplace(page,std::move(block)).first;
    }
    Page& block=it->second;
    double* data=block.data.get()+n*offset;
    const uint64_t bit=uint64_t(1)<<offset;
    if(!(block.ready&bit)){
      fill(data);
      block.ready|=bit;
    }
    return data;
  }
};

// Only lambda, X and the fixed random-effect design enter these products.
// Reuse the final REML weights or Woodbury factor, never its transformed X,y.
struct ScanDesign {
  vector<double> xx,wx,wzz,weights,C,solX;
  bool valid;
  std::unique_ptr<Columns> products;
  ScanDesign(const Input& s,double lambda,Profile& fitted,bool memo):
    xx(s.xx,s.xx+s.p*s.p),wx(s.mode==2?0:(size_t)s.m*s.p),
    wzz(s.mode==2?0:s.m),solX(s.r*s.p),products(memo?new Columns:nullptr){
    const int p=s.p,m=s.m,r=s.r;
    if(s.mode!=2){
      // 2.2: X'X - lambda (S'X)' W (S'X); 2.3: X*' W X*.
      const bool ri=s.mode==0;
      (ri?weights:wzz).swap(fitted.weights);
      const ReadArray w(ri?weights.data():wzz.data(),m);
      if(ri)WriteArray(wzz.data(),m)=w*ReadArray(s.d,m);
      WriteMatrix(wx.data(),m,p).array()=ReadMatrix(s.x,m,p).array().colwise()*w;
      for(int a=0;a<p;++a)for(int b=0;b<=a;++b)
        xx[a*p+b]+=(ri?-lambda:1.)*dot(wx.data()+a*m,s.x+b*m,m);
    }else{
      C.swap(fitted.C);
      std::copy(s.ux,s.ux+r*p,solX.begin());
      for(int a=0;a<p;++a){
        solve_system(C.data(),solX.data()+a*r,r);
        for(int b=0;b<=a;++b)
          xx[a*p+b]-=lambda*dot(s.ux+a*r,solX.data()+b*r,r);
      }
    }
    valid=chol(xx.data(),p);
  }
};

struct ScanCache {
  Budget squaresBytes,productsBytes,boundaryBytes,designBytes;
  Columns squares;
  std::mutex lock;
  std::unordered_map<double,std::shared_ptr<ScanDesign>> designs;
  ScanCache(size_t bytes,bool lowrank):squaresBytes(lowrank?0:bytes/2),
    productsBytes(lowrank?bytes*3/8:bytes/8),boundaryBytes(lowrank?bytes*3/8:bytes/8),
    designBytes(bytes/4){}
  std::shared_ptr<ScanDesign> get(const Input& s,double lambda,Profile& fitted){
    // Keep space for the frequent boundary fits even with many unique lambdas.
    const size_t bytes=sizeof(Columns)+512+sizeof(double)*(
      (size_t)s.p*s.p+(s.mode==2?(size_t)s.r*(s.r+s.p):(size_t)s.m*(s.p+2)));
    const bool boundary=lambda==0 || lambda==phi_upper || std::isinf(lambda);
    bool keep=false;
    {
      std::lock_guard<std::mutex> guard(lock);
      auto it=designs.find(lambda);
      if(it!=designs.end())return it->second;
      if(boundary || (designs.size()<64 && designBytes.left.load()>=4*bytes))
        keep=designBytes.take(bytes);
    }
    auto result=std::make_shared<ScanDesign>(s,lambda,fitted,keep);
    if(!keep)return result;
    std::lock_guard<std::mutex> guard(lock);
    auto entry=designs.emplace(lambda,result);
    if(!entry.second)designBytes.left.fetch_add(bytes);
    return entry.first->second;
  }
};

void scan_gene(const Input& s,int j,double lambda,const double* geno,
               const double* ug,const double* xg,const double* gg,
               const int* ix,int first,int last,double* out,Profile& fitted,
               ScanCache& cache,const unsigned char* uses){
  const int p=s.p,m=s.m,r=s.r;
  const double* y=s.y+(size_t)m*j;
  auto design=cache.get(s,lambda,fitted);
  if(!design->valid){std::fill(out+first,out+last,NAN);return;}
  const auto& xx=design->xx;
  const auto& wx=design->wx;
  const auto& wzz=design->wzz;
  const auto& C=design->C;
  const auto& solX=design->solX;
  Budget& productBudget=(lambda==0 || lambda==phi_upper || std::isinf(lambda))?
      cache.boundaryBytes:cache.productsBytes;
  vector<double> xy(s.xy+p*j,s.xy+p*(j+1)),wy(s.mode==2?0:m),solY(r);
  double yy=s.yy[j];
  if(s.mode!=2){
    // 2.2.2 subtracts a donor correction from raw cell cross products.
    // 2.3.3 starts at zero and accumulates weighted rotated products.
    const bool ri=s.mode==0;
    const double scale=ri?-lambda:1.;
    const ReadArray w(ri?design->weights.data():wzz.data(),m);
    WriteArray(wy.data(),m)=w*ReadArray(y,m);
    yy+=scale*dot(y,wy.data(),m);
    for(int a=0;a<p;++a)xy[a]+=scale*dot(s.x+a*m,wy.data(),m);
  }else{
    // 2.4.2: original U'y, solved against the final I + lambda U'U.
    const double* uy=s.uy+(size_t)j*r;
    std::copy(uy,uy+r,solY.begin());
    solve_system(C.data(),solY.data(),r);
    yy-=lambda*dot(uy,solY.data(),r);
    for(int a=0;a<p;++a)xy[a]-=lambda*dot(s.ux+a*r,solY.data(),r);
  }
  // 2.1: beta_0,j and y'P_j y_j are never shared across genes.
  vector<double> beta0=xy;
  solve_system(xx.data(),beta0.data(),p);
  const double yPy=yy-dot(xy.data(),beta0.data(),p);
  vector<double> scratch(p+1),v(p),solZ(r);
  for(int l=first;l<last;++l){
    const int k=ix[l];
    const double* z=geno+(size_t)k*m;
    const bool shared=!uses || uses[k]>1;
    const double* uz=s.mode==2?ug+(size_t)k*r:nullptr;
    const double zy=s.mode==2?dot(z,y,m)-lambda*dot(uz,solY.data(),r):dot(z,wy.data(),m);
    auto adjusted=[&](double* zx){
      double zz=0;
      if(s.mode!=2){
        // 2.2.3 and 2.3.3: unweighted squares also work at other lambdas.
        for(int a=0;a<p;++a)zx[a]=dot(z,wx.data()+a*m,m);
        const double* sq=shared?cache.squares.get(k,m,cache.squaresBytes,[&](double* a){
          WriteArray(a,m)=ReadArray(z,m).square();
        }):nullptr;
        if(sq)zz=dot(wzz.data(),sq,m);
        else zz=(ReadArray(wzz.data(),m)*ReadArray(z,m).square()).sum();
      }else{
        // 2.4.3: ordinary products minus low-rank corrections.
        std::copy(uz,uz+r,solZ.begin());
        solve_system(C.data(),solZ.data(),r);
        WriteArray(zx,p)=ReadArray(xg+(size_t)k*p,p)-
          lambda*(ReadMatrix(solX.data(),r,p).array().colwise()*ReadArray(uz,r)).colwise().sum().transpose();
        zz=gg[k]-lambda*dot(uz,solZ.data(),r);
      }
      // 2.1: store z'H^-1 X and the final z'Pz, including the v_jk solve.
      std::copy(zx,zx+p,v.begin());
      solve_system(xx.data(),v.data(),p);
      zx[p]=zz-dot(zx,v.data(),p);
    };
    const double* zx=shared && design->products ?
      design->products->get(k,p+1,productBudget,adjusted):nullptr;
    if(!zx){adjusted(scratch.data());zx=scratch.data();}
    const double zPy=zy-dot(zx,beta0.data(),p);
    const double zPz=zx[p];
    out[l]=(zPz>0 && yPy>0)?zPy/(std::sqrt(zPz)*std::sqrt(yPy)):NAN;
  }
}
}

// [[Rcpp::export]]
SEXP scan_cache(double mib,bool lowrank){
  if(!std::isfinite(mib)||mib<0||mib>4096)stop("Invalid cache size in MiB");
  return XPtr<ScanCache>(new ScanCache((size_t)(mib*1048576),lowrank),true,
                          Rf_install("lmm_scan_cache_v1"));
}

// In-memory rotations and shared cross products of entire column batches.
// [[Rcpp::export]]
NumericMatrix cross_block(NumericMatrix A, NumericMatrix B){
  if(A.nrow()!=B.nrow())stop("Unmatched rows in cross product");
  NumericMatrix out(A.ncol(),B.ncol());
  WriteMatrix(out.begin(),out.nrow(),out.ncol()).noalias()=
    ReadMatrix(A.begin(),A.nrow(),A.ncol()).transpose()*ReadMatrix(B.begin(),B.nrow(),B.ncol());
  return out;
}

// [[Rcpp::export]]
NumericVector column_ss(NumericMatrix A){
  NumericVector out(A.ncol());
  WriteArray(out.begin(),A.ncol())=ReadMatrix(A.begin(),A.nrow(),A.ncol())
    .colwise().squaredNorm().transpose().array();
  return out;
}

// 2.2.4: aggregate unscaled subject sums; never expand genotypes to cells.
// [[Rcpp::export]]
NumericMatrix subject_sums(NumericMatrix A,IntegerVector id,int m){
  if(id.size()!=A.nrow()||m<1)stop("Invalid subject data");
  for(int i:id)if(i<1||i>m)stop("Invalid subject index");
  NumericMatrix result(m,A.ncol());
  for(int j=0;j<A.ncol();++j)for(int i=0;i<A.nrow();++i)
    result(id[i]-1,j)+=A(i,j);
  return result;
}

// [[Rcpp::export]]
List paper_scan(int mode, NumericMatrix X, NumericMatrix Y, NumericMatrix G,
 NumericVector d, NumericMatrix XX, NumericMatrix XY, NumericVector YY,
 NumericMatrix gram, NumericMatrix UX, NumericMatrix UY, NumericMatrix UG,
 NumericMatrix XG, NumericVector GG, IntegerVector starts, IntegerVector idx,
 int df,bool limit_ok,int threads,SEXP memo,bool persistent){
  const int p=X.ncol(),m=X.nrow(),ng=Y.ncol(),r=gram.nrow(),ns=G.ncol();
  if(mode<0||mode>2||p<1||m<1||ng<1||G.nrow()!=m||Y.nrow()!=m||
     XX.nrow()!=p||XX.ncol()!=p||XY.nrow()!=p||XY.ncol()!=ng||YY.size()!=ng||
     starts.size()!=ng+1||starts[0]!=0||starts[ng]!=idx.size()||
     threads<1||df<2||
     (mode!=2 && d.size()!=m)||(limit_ok && mode!=1))
    stop("Invalid profile inputs");
  if(mode==2 && (r<1||gram.ncol()!=r||UX.nrow()!=r||UX.ncol()!=p||UY.nrow()!=r||
     UY.ncol()!=ng||UG.nrow()!=r||UG.ncol()!=ns||XG.nrow()!=p||XG.ncol()!=ns||GG.size()!=ns))
    stop("Invalid Woodbury products");
  for(int k:idx)if(k<0||k>=ns)stop("SNP index out of range");
  if(TYPEOF(memo)!=EXTPTRSXP || R_ExternalPtrTag(memo)!=Rf_install("lmm_scan_cache_v1") ||
     !R_ExternalPtrAddr(memo))stop("Create a new cache in this session");
  ScanCache& cache=*static_cast<ScanCache*>(R_ExternalPtrAddr(memo));
  vector<unsigned char> uses(persistent?0:ns,0);
  if(!persistent)for(int k:idx)if(uses[k]<2)++uses[k];
  for(int j=0;j<ng;j++)if(starts[j+1]<=starts[j])stop("Empty cis window");
  Input input={mode,p,m,r,df,X.begin(),Y.begin(),d.begin(),XX.begin(),XY.begin(),
               YY.begin(),gram.begin(),UX.begin(),UY.begin()};
  const int *ptr=starts.begin(),*ix=idx.begin();
  const double *geno=G.begin(),*ug=UG.begin(),*xg=XG.begin(),*gg=GG.begin();
  NumericMatrix fit(ng,4);
  NumericVector correlations(idx.size());
  double *fit_out=fit.begin(),*out=correlations.begin();
  const Spectrum spectrum(d.begin(),mode==2?0:m);
  #pragma omp parallel for num_threads(threads) schedule(dynamic,4)
  for(int j=0;j<ng;j++){
    Profile model(input,j,spectrum);
    // Profile out residual variance and optimize phi = sigma_u^2 / sigma_e^2.
    const auto f=[&](double ratio){return model.eval(ratio);};
    double phi = Brent_fmin(0.00, phi_upper, f, 2e-5);
    if(!std::isfinite(phi)){fit_out[j]=NAN;continue;}
    const double base=f(0.0),upper=f(phi_upper);
    double best=f(phi);
    if(upper<best){phi=phi_upper;best=upper;}
    const double tol=1e-11*std::max(1.,std::abs(best-base))+1e-12*df;
    if(base<=best+tol){phi=0;best=base;}
    // A pure random effect is a separate boundary model, not a finite phi.
    if(limit_ok){
      const double bound=f(inf);
      if(bound<base-tol && bound<=best+tol)phi=inf;
    }
    const double lambda=phi;
    const double obj=model.eval(lambda);
    if(!std::isfinite(base)||!std::isfinite(obj)){
      fit_out[j]=NAN;continue;
    }
    double variance=model.rss/df;
    fit_out[j]=lambda;fit_out[j+ng]=std::isinf(lambda)?0:variance;
    fit_out[j+2*ng]=std::isinf(lambda)?variance:lambda*variance;
    fit_out[j+3*ng]=-.5*obj;
    scan_gene(input,j,lambda,geno,ug,xg,gg,ix,ptr[j],ptr[j+1],out,
              model,cache,persistent?nullptr:uses.data());
  }
  return List::create(_["fit"]=fit,_["r"]=correlations);
}

// Equal weights. Evaluate cot(pi*p) from the nearer tail.
// [[Rcpp::export]]
List batch_acat(NumericVector ps,IntegerVector starts,int threads){
  const int m=starts.size()-1;
  const int *ptr=starts.begin();
  const double *p=ps.begin();
  NumericVector gp(m);
  IntegerVector lead(m);
  double *a=gp.begin();int *b=lead.begin();
  const long double pi=std::acos(-1.L);
  #pragma omp parallel for num_threads(threads) schedule(static)
  for(int j=0;j<m;j++){
    int first=ptr[j],last=ptr[j+1],best=first;
    long double sum=0;
    bool one=false;
    for(int l=first;l<last;l++){
      if(p[l]<p[best])best=l;
      if(p[l]==1)one=true;
      if(p[l]>0 && p[l]!=1 && p[l]!=0.5)
        sum+=(p[l]<0.5?1.L:-1.L)/std::tan(pi*std::min(p[l],1-p[l]));
    }
    b[j]=best+1;
    // Match the CCT_modified endpoint policy used for the comparison.
    a[j]=p[best]==0?0:one?std::min(1.,(last-first)*p[best]):
          double(std::atan2((long double)(last-first),sum)/pi);
  }
  return List::create(_["p"]=gp,_["lead"]=lead);
})---", env=.acat_backend,
                cacheDir=file.path(tools::R_user_dir("lmm_egene_acat","cache"),"build"))

# Session-local, optional. Use a fresh object for a new analysis.
lmm_egene_cache <- function(mib=128) {
  stopifnot(is.numeric(mib),length(mib)==1L,is.finite(mib),mib>=0,mib<=4096)
  state <- new.env(parent=emptyenv())
  state$mib <- as.double(mib)
  class(state) <- "lmm_egene_cache"
  state
}

# Cache the null design once for every group of genes sharing X and K.
.profile_design <- function(X, random, subject=NULL, K=NULL, U=NULL, cache=NULL) {
  force(subject); force(K); force(U); force(cache)
  n <- nrow(X); p <- ncol(X); df <- n-p
  XX <- crossprod(X)
  # Rank and identifiability checks only. Neither X nor Y is transformed.
  R <- tryCatch(chol(XX),error=function(e)NULL)
  if (df<2L || is.null(R) || any(diag(R)^2<=1e-14*diag(XX)))
    stop("Need full rank fixed effects and n>rank(X)+1")
  projected_ss <- function(AX)colSums(backsolve(R,t(AX),transpose=TRUE)^2)
  cross_block <- .acat_backend$cross_block
  column_ss <- .acat_backend$column_ss
  blank <- matrix(numeric(),0L,0L)
  mode <- match(random,c("subject_ri","kinship","lowrank"))-1L
  allow_limit <- FALSE
  if(random=="subject_ri"){
    id <- subject; ni <- as.numeric(tabulate(id)); m <- length(ni)
    stopifnot(length(id)==n,all(ni>0),m>1,n>m)
    SX <- .acat_backend$subject_sums(X,id,m)
    if(n-sum(projected_ss(SX))<=1e-12*n)stop("Donor effects are confounded with X")
    prepare <- function(G)list(G=G,UG=blank,XG=blank,GG=numeric())
    block <- function(Y){
      SY <- .acat_backend$subject_sums(Y,id,m)
      ss <- column_ss(Y)
      XY <- cross_block(X,Y)
      # Check within-subject energy using only small cross products and sums.
      b <- backsolve(R,backsolve(R,XY,transpose=TRUE))
      rss <- ss-colSums(XY*b)
      if(any(rss-colSums((SY-SX%*%b)^2/ni)<=1e-13*rss))
        stop("Degenerate within-subject residual energy")
      list(X=SX,Y=SY,d=ni,XX=XX,XY=XY,YY=ss,
           gram=blank,UX=blank,UY=blank)
    }
  }else if(random=="kinship"){
    stopifnot(identical(dim(K),c(n,n)),max(abs(K-t(K)))<=1e-8*max(1,max(abs(K))))
    e <- eigen(K,symmetric=TRUE)
    scale <- max(e$values)
    if(scale<=0 || min(e$values)< -1e-6*max(1,scale))stop("Invalid kinship matrix")
    D <- pmax(0,e$values)
    if(diff(range(D))<=1e-12*scale)stop("Non-identifiable kinship covariance")
    Q <- e$vectors
    Xstar <- cross_block(Q,X)
    # A centered GRM often has its sole null vector in the intercept space.
    # Only in that case can we ignore its zero variance in the pure-K limit.
    null <- D<=1e-12*scale
    allow_limit <- !any(null) || all(abs(1-projected_ss(Xstar[null,,drop=FALSE]))<1e-12)
    if(allow_limit && any(null))D[null] <- 0
    prepare <- function(G)list(G=cross_block(Q,G),UG=blank,XG=blank,GG=numeric())
    block <- function(Y){
      list(X=Xstar,Y=cross_block(Q,Y),d=D,XX=matrix(0,p,p),
           XY=matrix(0,p,ncol(Y)),YY=numeric(ncol(Y)),
           gram=blank,UX=blank,UY=blank)
    }
  }else{
    gram <- crossprod(U); UX <- crossprod(U,X)
    scale <- max(colSums(abs(gram)))
    if(scale<=0 || sum(diag(gram))-sum(projected_ss(UX))<=1e-12*scale)
      stop("No identifiable low-rank effect beyond X")
    prepare <- function(G)list(G=G,UG=cross_block(U,G),XG=cross_block(X,G),GG=column_ss(G))
    block <- function(Y){
      list(X=X,Y=Y,d=numeric(),XX=XX,XY=cross_block(X,Y),YY=column_ss(Y),
           gram=gram,UX=UX,UY=cross_block(U,Y))
    }
  }
  compute <- function(Y,G,offsets,idx,threads){
    persistent <- !is.null(cache)
    if(persistent && identical(cache$geno$raw,G,num.eq=FALSE)){
      genotype <- cache$geno
    }else{
      mib <- if(persistent)cache$mib else 128
      genotype <- list(raw=G,prepared=prepare(G),memo=.acat_backend$scan_cache(mib,mode==2L))
      if(persistent)cache$geno <- genotype
    }
    z <- block(Y)
    do.call(.acat_backend$paper_scan,c(list(mode=mode,memo=genotype$memo,persistent=persistent),
      z,genotype$prepared,
      list(starts=offsets,idx=idx,df=df,limit_ok=allow_limit,threads=threads)))
  }
  list(compute=compute,df=df,random=random)
}

.profile_scan <- function(design,Y,G,cis,threads=1L,return_scans=FALSE){
  ids <- colnames(Y); snps <- colnames(G); ng <- ncol(Y)
  stopifnot(length(ids)==ng,length(snps)==ncol(G),!anyDuplicated(ids),!anyDuplicated(snps),
            !anyNA(ids),!anyNA(snps),length(threads)==1,threads>=1,threads==as.integer(threads),
            is.list(cis),!is.data.frame(cis),length(cis)==ng)
  if(!is.null(names(cis)))cis <- cis[ids]
  count <- lengths(cis)
  stopifnot(all(count>0),sum(as.double(count))<.Machine$integer.max)
  offsets <- c(0L,cumsum(count))
  ix <- unlist(cis,use.names=FALSE)
  if(is.character(ix)) ix <- match(ix,snps)
  stopifnot(is.numeric(ix),length(ix)==sum(count),!anyNA(ix),all(ix==floor(ix)),min(ix)>=1,max(ix)<=ncol(G))
  z <- design$compute(Y,G,offsets,as.integer(ix)-1L,threads)
  fit <- z$fit
  lambda <- fit[,1]
  fail <- which(is.na(lambda)|lambda<0|!is.finite(fit[,2])|!is.finite(fit[,3])|!is.finite(fit[,4]))
  if(length(fail))stop("Profile REML failed for ",paste(ids[fail],collapse=", "))
  r <- z$r
  if(any(!is.finite(r))||any(abs(r)>1.000001))stop("Degenerate or unstable SNP or gene, check inputs")
  r <- pmin(1,pmax(-1,r))
  df <- design$df-1L
  nominal <- 2*pt(-abs(r)*sqrt(df/pmax(1e-15,1-r*r)),df)
  out <- .acat_backend$batch_acat(nominal,offsets,threads)
  genes <- data.frame(gene_id=ids,n_cis=count,lambda=lambda,sigma_e2=fit[,2],sigma_u2=fit[,3],
                      reml_status=ifelse(lambda==0,"zero_random",ifelse(is.infinite(lambda),"zero_residual",
                                         ifelse(lambda==10000,"upper_bound","interior"))),
                      df=df,lead_snp=snps[ix[out$lead]],lead_p=nominal[out$lead],gene_p=out$p,row.names=NULL)
  list(genes=genes,nominal=if(return_scans)nominal,offsets=offsets)
}

lmm_egene_acat <- function(Y,G,cis,X=NULL,random=c("subject_ri","kinship","lowrank"),
                           subject=NULL,K=NULL,U=NULL,alpha=.05,threads=1L,return_scans=FALSE,
                           cache=NULL) {
  random <- match.arg(random)
  n <- nrow(Y)
  if(is.null(X))X <- matrix(1,n,1)
  check <- function(a,nr,ids=NULL){
    if(!is.matrix(a)||!is.numeric(a)||!ncol(a)||nrow(a)!=nr||any(!is.finite(a)))
      stop("Expected finite numeric matrix with matching rows")
    if(!is.null(ids)&&!is.null(rownames(a))&&!identical(rownames(a),ids))stop("Row ID mismatch")
    storage.mode(a) <- "double"
    a
  }
  Y <- check(Y,n); X <- check(X,n,rownames(Y))
  G <- check(G,if(random=="subject_ri")nrow(G) else n,if(random!="subject_ri")rownames(Y))
  stopifnot(!anyDuplicated(rownames(Y)),!anyDuplicated(rownames(G)),length(alpha)==1,alpha>0,alpha<1)
  if(random=="subject_ri"){
    stopifnot(length(subject)==n,!anyNA(subject))
    subject <- if(is.null(rownames(G)))as.integer(factor(subject)) else match(as.character(subject),rownames(G))
    stopifnot(!anyNA(subject),max(subject)==nrow(G))
  }else if(random=="kinship"){
    K <- check(K,n,rownames(Y))
    if(!is.null(colnames(K))&&!is.null(rownames(Y))&&!identical(colnames(K),rownames(Y)))stop("K column ID mismatch")
  }else U <- check(U,n,rownames(Y))
  if(is.null(cache)){
    design <- .profile_design(X,random,subject,K,U)
  }else{
    if(!is.environment(cache)||!inherits(cache,"lmm_egene_cache"))
      stop("Use cache=lmm_egene_cache()")
    # Compare values and order, not labels alone. Y and cis are never cached.
    key <- list(random,X,subject,K,U,rownames(Y),cache$mib)
    if(!identical(cache$key,key,num.eq=FALSE)){
      cache$key <- cache$geno <- cache$design <- NULL
      cache$design <- .profile_design(X,random,subject,K,U,cache)
      cache$key <- key
    }
    design <- cache$design
  }
  ans <- .profile_scan(design,Y,G,cis,threads,return_scans)
  ans$genes$bh_adjusted_p <- p.adjust(ans$genes$gene_p,"BH")
  ans$genes$eGene <- ans$genes$bh_adjusted_p<=alpha
  ans$eGenes <- ans$genes$gene_id[ans$genes$eGene]
  ans$settings <- list(random=random,alpha=alpha,threads=threads,method="Profile REML + ACAT + BH")
  ans
}
