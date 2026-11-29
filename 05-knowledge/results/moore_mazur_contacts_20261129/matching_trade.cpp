// Exhaustive strict descent and certificate for simultaneous trades on disjoint strips.
#include "contact_chart.hpp"
using namespace contact;
struct Move {int i,j,s,cost;};
bool disjoint(const Move& a,const Move& b) {
    return a.i!=b.i && a.i!=b.j && a.j!=b.i && a.j!=b.j;
}
int mixed(const Chart& chart,const Move& x,const Move& y) {
    auto &a=chart.shift;
    int oldx=a[x.i][x.j],oldy=a[y.i][y.j];
    int forward=mod(a[x.j][y.i]+a[y.j][x.i]);
    int reverse=mod(a[x.j][y.j]+a[y.i][x.i]);
    auto count=[&](int s,int t) {
        return (mod(mod(s+t)+forward)==0)+(mod(mod(s-t)+reverse)==0);
    };
    return count(x.s,y.s)-count(x.s,oldy)-count(oldx,y.s)+count(oldx,oldy);
}
struct Scan {
    const Chart& chart;
    int rank;
    std::vector<Move> moves,witness;
    std::vector<int> chosen;
    std::vector<std::vector<int>> negative, credit;
    std::vector<std::vector<signed char>> interaction;
    int best=0;
    unsigned long long tested=0;

    Scan(const Chart& input,int r):chart(input),rank(r) {
        // In an inclusion-minimal improving set of r trades, deleting any one
        // would bring the gain to >=0. Each of its mixed corrections is >= -4.
        auto& a=chart.shift;
        for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)for(int s=0;s<q;++s) {
            int c=chart.threes[i][j][s]-chart.threes[i][j][a[i][j]];
            if(s!=a[i][j] && !chart.twos[i][j][s] && c<4*(rank-1))moves.push_back({i,j,s,c});
        }
        int initial=int(moves.size());
        // Drop a move if even its r-1 best remaining partners cannot repay its cost.
        for(;;){
            std::vector<Move> viable;
            for(auto &x:moves) {
                std::array<int,5> freq{};
                for(auto &y:moves)if(disjoint(x,y)) {
                    int correction=mixed(chart,x,y);
                    if(correction<0)++freq[-correction];
                }
                int bound=x.cost,left=rank-1;
                for(int p=4;p>0;--p){int use=std::min(left,freq[p]);bound-=use*p;left-=use;}
                if(bound<0)viable.push_back(x);
            }
            if(viable.size()==moves.size())break;
            moves.swap(viable);
        }
        // Explore low-cost candidates first; colliding strips are ineligible.
        std::stable_sort(moves.begin(),moves.end(),[](auto& x,auto& y){return x.cost<y.cost;});
        int count=int(moves.size());
        interaction.assign(count,std::vector<signed char>(count,100));
        for(int i=0;i<count;++i)for(int j=0;j<i;++j)if(disjoint(moves[i],moves[j]))
            interaction[i][j]=interaction[j][i]=mixed(chart,moves[i],moves[j]);
        negative.resize(count);credit.assign(count,std::vector<int>(rank+1));
        for(int i=0;i<count;++i){
            std::vector<int> values;
            for(int j=0;j<count;++j)if(interaction[i][j]<0){
                negative[i].push_back(j);values.push_back(interaction[i][j]);
            }
            std::sort(values.begin(),values.end());
            for(int t=1;t<=rank;++t)credit[i][t]=credit[i][t-1]+(t<=int(values.size())?values[t-1]:0);
        }
        std::cout<<" rank "<<rank<<" candidates "<<initial<<" survive "<<count;
    }
    void connected(std::vector<int> extension,int cost,int root) {
        ++tested;
        if(cost<0){best=cost;for(int i:chosen)witness.push_back(moves[i]);return;}
        int remaining=rank-int(chosen.size());
        if(!remaining)return;
        // Every member of a minimal improving set has negative marginal cost.
        for(int i:chosen) {
            int marginal=moves[i].cost;
            for(int j:chosen)if(i!=j)marginal+=interaction[i][j];
            if(marginal+credit[i][remaining]>=0)return;
        }
        // Enumerate connected negative-interaction sets once, by their least root.
        while(!extension.empty() && best==0) {
            int w=extension.back();extension.pop_back();
            int delta=moves[w].cost;bool fits=true;
            for(int i:chosen){int g=interaction[i][w];if(g==100){fits=false;break;}delta+=g;}
            if(!fits)continue;
            auto next=extension;
            for(int v:negative[w]) if(v>root) {
                bool fresh=true;
                for(int i:chosen)if(i==v || interaction[i][v]<0 || interaction[i][v]==100){fresh=false;break;}
                if(fresh)next.push_back(v);
            }
            chosen.push_back(w);connected(next,cost+delta,root);chosen.pop_back();
        }
    }
    void search(){
        for(int i=0;i<int(moves.size()) && best==0;++i){
            std::vector<int> extension;
            for(int v:negative[i])if(v>i)extension.push_back(v);
            chosen.push_back(i);connected(extension,moves[i].cost,i);chosen.pop_back();
        }
    }
};
int main(int argc,char**argv){
    if(argc!=4){std::cerr<<"usage: matching_trade INPUT MAX_SUPPORT OUTPUT\n";return 2;}
    Chart chart(read(argv[1]));
    int bound=std::atoi(argv[2]);if(bound<1 || bound>7)return 2;
    bool improved=true;
    while(improved){
        improved=false;
        for(int rank=1;rank<=bound;++rank) {
            Scan scan(chart,rank);scan.search();
            std::cout<<" tested "<<scan.tested<<" gain "<<-scan.best*q<<std::endl;
            if(scan.best>=0)continue;
            int before=chart.squares;
            for(auto m:scan.witness)chart.install(m.i,m.j,m.s);
            assert(chart.squares==before+scan.best);
            std::cout<<"squares "<<q*chart.squares<<std::endl;
            improved=true;break;
        }
    }
    assert(Chart(chart.shift).squares==chart.squares);save(chart.shift,argv[3]);
}
