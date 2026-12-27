#include "spin_half.hpp"
#include <algorithm>
#include <cmath>
#include <random>

// The thermal ring has exactly the engine's physical modulus law.
// Discard old times, update the marginal word, and lift from the new
// conditional law. Keep the per-site and total storage limits symmetric.
extern "C" int v37_worldline(int n,double beta,double J,double h,double g,
                             int* root,int* count,double (*times)[512],
                             std::uint64_t seed) {
    if(n<3 || n>128 || !(beta*g>0)) return 0;
    // A thermal run has fixed parameters. Allow repeated library calls
    // on another ring without reusing the old conditional distributions.
    static thread_local std::unique_ptr<pmr37::SpinHalf> engine;
    static thread_local int last_n;
    static thread_local double last_j,last_h,last_g;
    if(!engine || n!=last_n || J!=last_j || h!=last_h || g!=last_g ||
       beta!=engine->inverse_temperature()) {
        pmr37::SpinModel m(n);
        for(int i=0;i<n;i++) {
            m.diagonal.push_back({-J,{i,(i+1)%n}});
            m.diagonal.push_back({-h,{i}});
            m.hop({i},-g);
        }
        engine.reset(new pmr37::SpinHalf(m,beta));
        last_n=n; last_j=J; last_h=h; last_g=g;
    }
    std::vector<std::pair<double,int>> old;
    pmr37::List z(n),w;
    for(int j=0;j<n;j++){
        z[j]=(root[j]+1)/2;
        for(int k=0;k<count[j];k++) old.emplace_back(times[j][k],j);
    }
    std::sort(old.begin(),old.end());
    for(auto e:old) w.push_back(e.second);
    double correction;
    if(w.size()>4094 || !engine->draw(z,w,seed,correction,pmr37::host_move) || w.size()>4094) return 0;
    pmr37::List multiplicity(n);
    for(int i:w) if(++multiplicity[i]>=500) return 0;
    auto t=engine->times();
    for(int i=0;i<n;i++){root[i]=2*z[i]-1;count[i]=0;}
    for(size_t k=0;k<w.size();++k) times[w[k]][count[w[k]]++]=t[k];
    return 1;
}
