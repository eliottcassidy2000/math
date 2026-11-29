#include "contact_chart.hpp"
using namespace contact;

int main(int argc,char**argv) {
    if(argc!=5 && argc!=6){std::cerr<<"usage: contact_basin INPUT SEED EPOCHS OUTPUT [twist]\n";return 2;}
    bool twist=argc==6 && std::string(argv[5])=="twist";
    if(argc==6 && !twist)return 2;
    Board best=read(argv[1]);
    Random rng{std::stoull(argv[2])};
    int best_score=physical_score(Chart(best),twist);save(best,argv[4]);
    std::cout<<"initial "<<best_score<<std::endl;
    Board basin=best;
    for(int epoch=0;epoch<std::atoi(argv[3]);++epoch) {
        if(epoch%15==0)basin=best;
        Chart chart(basin);
        int accepted=0,hot=1+rng.below(4);
        int heat=2+rng.below(6);
        // Sample feasible uphill and flat moves. Then take neutral or improving single-strip choices.
        for(int stage=0;stage<2;++stage){
            const int passes=stage==0 ? hot : 24;
            for(int pass=0;pass<passes;++pass) {
                int moves=0;
                std::vector<std::pair<int,int>> pairs;
                for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)pairs.emplace_back(i,j);
                for(int k=int(pairs.size())-1;k>0;--k)std::swap(pairs[k],pairs[rng.below(k+1)]);
                for(auto [i,j]:pairs) {
                    if(twist && pinned(i,j)) continue;
                    auto& price=chart.threes[i][j]; auto blocked=forbidden(chart,i,j,twist);
                    int old=chart.shift[i][j],opt=old,ties=1;
                    for(int s=0;s<q;++s) if(s!=old && !blocked[s]) {
                        if(price[s]<price[opt]) {opt=s;ties=1;}
                        else if(price[s]==price[opt] && rng.below(++ties)==0)opt=s;
                    }
                    if(stage==0 && opt==old && rng.below(32)==0) {
                        int allowance=1+rng.below(heat),chosen=0;
                        for(int s=0;s<q;++s)
                            if(!blocked[s] && price[s]>price[old] && price[s]<=price[old]+allowance)
                                if(rng.below(++chosen)==0)opt=s;
                    }
                    if(opt!=old){chart.install(i,j,opt);++moves;++accepted;}
                    if(physical_score(chart,twist)<best_score) {
                        best_score=physical_score(chart,twist);best=chart.shift;
                        save(best,argv[4]);
                        std::cout<<"record "<<best_score<<" epoch "<<epoch<<" moves "<<accepted<<std::endl;
                    }
                }
                if(!moves)break;
            }
        }
        auto exact=Chart(chart.shift).squares;assert(exact==chart.squares);
        if(physical_score(chart,twist)==best_score)best=chart.shift;
        basin=physical_score(chart,twist)<=best_score+22*q ? chart.shift : best;
        if(epoch%10==0)std::cout<<"epoch "<<epoch<<", accepted "<<accepted<<", best "<<best_score<<std::endl;
    }
    assert(physical_score(Chart(best),twist)==best_score);
    save(best,argv[4]);
}
