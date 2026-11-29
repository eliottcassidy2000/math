#include "contact_chart.hpp"
using namespace contact;

int main(int argc,char**argv) {
    if(argc!=5) {std::cerr<<"usage: contact_tabu INPUT SEED BLOCKS OUTPUT\n";return 2;}
    bool twist=true;
    Board best=read(argv[1]);
    Random rng{std::stoull(argv[2])};
    int best_score=physical_score(Chart(best),twist);save(best,argv[4]);
    std::cout<<"initial "<<best_score<<std::endl;
    for(int k=0;k<std::atoi(argv[3]);++k){
        Chart chart(best); // each private excursion restarts at a best record
        std::array<std::array<int,n>,n> frozen{};
        int length=1000+rng.below(1000),tenure=12+rng.below(70);
        for(int t=1;t<=length;++t){
            int proposed=std::numeric_limits<int>::max(),ties=0;
            int bi=-1,bj=-1,bs=-1;
            int samples=t<length/5 ? 60 : (t<length*2/3 ? 240 : 450);
            for(int sample=0;sample<samples;++sample) {
                int i=rng.below(n), j=rng.below(n-1);if(j>=i)++j;
                if(j<i)std::swap(i,j);
                if(frozen[i][j]>t || pinned(i,j))continue;
                auto &price=chart.threes[i][j];auto blocked=forbidden(chart,i,j,twist);
                    int old=chart.shift[i][j];
                for(int v=0;v<q;++v)if(!blocked[v] && v!=old) {
                    int change=price[v]-price[old];
                    if(change<proposed){proposed=change;ties=1;bi=i;bj=j;bs=v;}
                    else if(change==proposed && rng.below(++ties)==0){bi=i;bj=j;bs=v;}
                }
            }
            if(bi<0)continue;
            chart.install(bi,bj,bs);frozen[bi][bj]=t+tenure;
            if(physical_score(chart,twist)<best_score) {
                best_score=physical_score(chart,twist);best=chart.shift;save(best,argv[4]);
                std::cout<<"record "<<best_score<<" block "<<k<<" step "<<t<<std::endl;
            }
        }
        if(k%10==0)std::cout<<"block "<<k<<" best "<<best_score<<std::endl;
        assert(physical_score(Chart(chart.shift),twist)==physical_score(chart,twist));
    }
}
