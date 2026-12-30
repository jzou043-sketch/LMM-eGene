// Browser bindings for .profile_design and paper_scan. kernel.cjs prepends
// Profile, ScanDesign, the cache, Brent_fmin and scan_gene from LMM_eGene.R.
#include <Eigen/Eigenvalues>
using Eigen::MatrixXd;
using Eigen::VectorXd;
extern "C" __attribute__((import_module("env"),import_name("progress"))) void progress(int);

extern "C" int compute(int mode,int n,int p,int ng,int m,int ns,int r,
  const double* x,const double* y,double* geno,const double* structure,const int* id,
  const int* ptr,const int* ix,double* fit_out,double* out){
  ReadMatrix X(x,n,p), Y(y,n,ng);
  WriteMatrix G(geno,m,ns);
  MatrixXd XX=X.transpose()*X,XY,gram,UX,UY,UG,XG,SX,SY;
  VectorXd YY,GG,d;
  Eigen::LLT<MatrixXd> R(XX);
  if(R.info()!=Eigen::Success || (R.matrixLLT().diagonal().array().square()<=1e-14*XX.diagonal().array()).any())return 1;
  auto projected=[&](const MatrixXd& A)->VectorXd{
    MatrixXd b=R.matrixL().solve(A.transpose());
    return b.colwise().squaredNorm().transpose();
  };
  const int df=n-p;
  bool limit_ok=false;
  if(mode==1){
    ReadMatrix K(structure,n,n);
    if((K-K.transpose()).cwiseAbs().maxCoeff()>1e-8*std::max(1.,K.cwiseAbs().maxCoeff()))return 2;
    Eigen::SelfAdjointEigenSolver<MatrixXd> solver(K);
    if(solver.info()!=Eigen::Success)return 3;
    d=solver.eigenvalues().reverse();
    const double scale=d.maxCoeff();
    if(scale<=0||d.minCoeff() < -1e-6*std::max(1.,scale))return 3;
    d=d.cwiseMax(0.);
    if(scale-d.minCoeff()<=1e-12*scale)return 4;
    const auto Q=solver.eigenvectors().rowwise().reverse();
    SX.noalias()=Q.transpose()*X;
    SY.noalias()=Q.transpose()*Y;
    int nulls=(d.array()<=1e-12*scale).count();
    limit_ok=!nulls || ((projected(SX.bottomRows(nulls)).array()-1.).abs()<1e-12).all();
    if(limit_ok && nulls)d.tail(nulls).setZero();
    for(int k=0;k<ns;k+=256){
      auto block=G.middleCols(k,std::min(256,ns-k));
      block=(Q.transpose()*block).eval();
    }
    XX.setZero();XY.setZero(p,ng);YY.setZero(ng);
  }else{
    XY.noalias()=X.transpose()*Y;
    YY=Y.colwise().squaredNorm().transpose();
    if(mode==0){
      d.setZero(m);SX.setZero(m,p);SY.setZero(m,ng);
      for(int i=0;i<n;i++){
        d[id[i]]++;
        SX.row(id[i])+=X.row(i);
        SY.row(id[i])+=Y.row(i);
      }
      if(n-projected(SX).sum()<=1e-12*n)return 5;
      MatrixXd b=R.solve(XY);
      for(int j=0;j<ng;j++){
        const double rss=YY[j]-XY.col(j).dot(b.col(j));
        if(rss-((SY.col(j)-SX*b.col(j)).array().square()/d.array()).sum()<=1e-13*rss)return 6;
      }
    }else{
      ReadMatrix U(structure,n,r);
      gram.noalias()=U.transpose()*U;
      UX.noalias()=U.transpose()*X;
      const double scale=gram.cwiseAbs().colwise().sum().maxCoeff();
      if(scale<=0 || gram.trace()-projected(UX).sum()<=1e-12*scale)return 7;
      UY.noalias()=U.transpose()*Y;
      UG.noalias()=U.transpose()*G;
      XG.noalias()=X.transpose()*G;
      GG=G.colwise().squaredNorm().transpose();
    }
  }
  const double *ug=UG.data(),*xg=XG.data(),*gg=GG.data();
  const Input input={mode,p,m,r,df,mode==2?x:SX.data(),mode==2?y:SY.data(),
    d.data(),XX.data(),XY.data(),YY.data(),gram.data(),UX.data(),UY.data()};
  const Spectrum spectrum(d.data(),mode==2?0:m);
  ScanCache cache(128*1024*1024,mode==2);
  const bool persistent=false;
  vector<unsigned char> uses(ns,0);
  for(int i=0;i<ptr[ng];++i)if(uses[ix[i]]<2)++uses[ix[i]];
  for(int j=0;j<ng;++j){
    if(j*100LL/ng!=(j+1)*100LL/ng)progress(int((j+1)*100LL/ng));
    /* RCPP_SCAN */
  return 0;
}

extern "C" void combine(int m,const int* ptr,const double* p,double* a,int* b){
  /* RCPP_ACAT */
}
