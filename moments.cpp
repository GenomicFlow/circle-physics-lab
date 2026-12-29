// CircleDynamics optional generic inert-coordinate metrology kernel.
// Output population covariance and centroid of supplied observations; no inference.
#include <cstddef>
#include <cmath>
#include <limits>
extern "C" int circledynamics_moments(const double* x, std::size_t n,
                                      std::size_t d, double* center, double* covariance) {
  if (!x || !center || !covariance || n==0 || n>100000 || (d!=2&&d!=3)) return 1;
  long double sum[3]={}, centered[9]={};
  for(std::size_t i=0;i<n;++i)
    for(std::size_t k=0;k<d;++k){
      const double v=x[i*d+k];
      if(!std::isfinite(v)) return 2;
      sum[k]+=v;
    }
  for(std::size_t k=0;k<d;++k) sum[k]/=static_cast<long double>(n);
  for(std::size_t i=0;i<n;++i){
    long double delta[3]={};
    for(std::size_t k=0;k<d;++k) delta[k]=static_cast<long double>(x[i*d+k])-sum[k];
    for(std::size_t a=0;a<d;++a)
      for(std::size_t b=0;b<=a;++b) centered[a*d+b]+=delta[a]*delta[b];
  }
  for(std::size_t a=0;a<d;++a){
    if (!std::isfinite(static_cast<double>(sum[a]))) return 3;
    for(std::size_t b=0;b<=a;++b){
      const double v=static_cast<double>(centered[a*d+b]/static_cast<long double>(n));
      if(!std::isfinite(v)) return 3;
    }
  }
  for(std::size_t a=0;a<d;++a){
    center[a]=static_cast<double>(sum[a]);
    for(std::size_t b=0;b<=a;++b){
      const double v=static_cast<double>(centered[a*d+b]/static_cast<long double>(n));
      covariance[a*d+b]=covariance[b*d+a]=v;
    }
  }
  return 0;
}
