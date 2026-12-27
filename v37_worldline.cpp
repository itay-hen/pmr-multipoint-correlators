#include "closed_proposal.hpp"
#include <algorithm>
#include <cmath>
#include <random>

// Conditional on a proposed word, draw q ordered independent uniform times.
// The q! from this density cancels the auxiliary word factorial. The
// physical density still contains the integrated diagonal interaction.
extern "C" int v37_worldline(int n,double beta,double J,double h,double g,
                             int* root,int* count,double (*times)[512],
                             std::uint64_t seed) {
    if(n<3 || n>128 || !(beta*g>0)) return 0;
    static pmr37::Proposal engine(pmr37::List(n,2),[n](){
        std::vector<pmr37::Shift> labels(n);
        for(int i=0;i<n;i++) labels[i]={{i,1}};
        return labels;
    }());
    std::mt19937_64 rng(seed);
    using Event=std::pair<double,int>;
    std::vector<Event> old,next;
    pmr37::List z(n),w;
    for(int j=0;j<n;j++){
        z[j]=(root[j]+1)/2;
        for(int k=0;k<count[j];k++) old.emplace_back(times[j][k],j);
    }
    std::sort(old.begin(),old.end());
    for(auto e:old) w.push_back(e.second);
    auto log_density=[&](pmr37::List spins,const std::vector<Event>& events) {
        for(auto& s:spins) s=2*s-1;
        double value=0;
        for(int i=0;i<n;i++) value+=spins[i]*(h+J*spins[(i+1)%n]);
        double result=events.size()*std::log(beta*g),t=0;
        for(auto e:events){
            result+=(e.first-t)*value;
            t=e.first;
            int i=e.second;
            value-=2*spins[i]*(h+J*(spins[(i+n-1)%n]+spins[(i+1)%n]));
            spins[i]*=-1;
        }
        return result+(beta-t)*value;
    };
    double before=log_density(z,old),correction;
    if(!engine.draw(z,w,rng(),correction) || w.size()>4094) return 0;
    std::vector<double> t(w.size());
    auto uniform=[&](){return std::generate_canonical<double,53>(rng);};
    for(auto& a:t) a=beta*uniform();
    std::sort(t.begin(),t.end());
    pmr37::List multiplicity(n);
    for(size_t k=0;k<w.size();k++){
        if(++multiplicity[w[k]]>=500) return 0;
        next.emplace_back(t[k],w[k]);
    }
    if(std::log(uniform())>=log_density(z,next)-before) return 0;
    for(int i=0;i<n;i++){ root[i]=2*z[i]-1; count[i]=0; }
    for(auto e:next) times[e.second][count[e.second]++]=e.first;
    return 1;
}
