// Regression for fractional CASTLES-Pro annotations after differential loss.
#include <array>
#include <cmath>
#include <iostream>
#include <thread>
#include <unordered_map>
#include <vector>
using namespace std;
#ifdef LARGE_DATA
using score_t = __int128;
using length_t = long double;
#else
using score_t = long long;
using length_t = double;
#endif
#include "../src/multitree.hpp"

int main(){
    for(int depth : {1,2,0}) for(int split=0;split<3;++split){
        TripartitionInitializer init;
        init.nodes.resize(1);
        init.leafParent.resize(1);
        init.leafParent[0].resize(5);
        auto &nodes=init.nodes[0];
        auto leaf=[&](int taxon){
            int i=nodes.size();
            nodes.emplace_back();
            nodes[i].length=1;
            init.leafParent[0][taxon].push_back(i);
            return i;
        };
        auto join=[&](int small,int large,bool dup=false){
            int i=nodes.size();
            nodes.emplace_back();
            nodes[i].length=1;
            nodes[i].small=small;
            nodes[i].large=large;
            nodes[i].dup=dup;
            nodes[small].up=nodes[large].up=i;
            return i;
        };
        // X is outside the selected quartet. Each duplication has an X-only
        // copy and a copy containing A and X, so A has mass 2^(-depth).
        int a=leaf(0);
        if(depth)a=join(leaf(4),a);
        for(int i=0;i<depth;++i)a=join(leaf(4),a,true);
        int ab=join(a,leaf(1)), cd=join(leaf(2),leaf(3));
        join(ab,cd);
        Quadrupartition quad(init);
        int colors[]={0,1,2,3};
        swap(colors[1],colors[split+1]);
        for(int i=0;i<4;i++)quad.update(colors[i],i);
        for(int round=0;round<2;round++){
            auto obs=quad.annotate();
            auto scores=quad.score();
            auto rows=array<CustomizedAnnotation::Quadrupartition,3>{{obs.ab_cd,obs.ac_bd,obs.ad_bc}};
            for(int s=0;s<3;s++){
                const auto &r=rows[s];
                double weight=s==split?ldexp(1.,-depth):0;
                if(scores[s]!=(s==split) || r.quartetCnt!=weight ||
                   r.sumInternalLength!=2*weight || r.sumLengthA!=(1+depth+(depth>0))*weight ||
                   r.sumLengthB!=weight || r.sumLengthC!=weight || r.sumLengthD!=weight){
                    cerr<<"depth "<<depth<<" split "<<s<<" score "<<scores[s]
                        <<" expected weight "<<weight<<" observed "<<r.quartetCnt
                        <<" middle sum "<<r.sumInternalLength<<endl;
                    return 1;
                }
            }
            quad.update(-1,0);
            quad.update(colors[0],0);
        }
        if(depth){
            // All species colored. X occurs in both children, A in only one.
            quad.update(0,4);
            auto obs=quad.annotate();
            auto r=split==0?obs.ab_cd:split==1?obs.ac_bd:obs.ad_bc;
            double weight=1+ldexp(1.,-depth);
            if(quad.score()[split]!=1 || r.quartetCnt!=weight ||
               r.sumLengthA!=(depth==1?4.:3.75) || r.sumInternalLength!=2*weight)
                return 2;
        }
    }
    cout<<"Fractional CASTLES-Pro annotations passed"<<endl;
}
