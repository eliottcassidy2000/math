// Included after CyclicChart. Orient the triangle constraints on a shift cut.
struct StarMove {
    int center=0, shift=0, delta=0;
    std::uint64_t changed=0;
};

struct CutSearch {
    static constexpr int q=degree-1;
    using Mask=std::uint64_t;
    using Layers = std::array<std::array<std::array<int,q>,degree>,degree>;
    Layers h{};
    const CyclicChart &chart;

    explicit CutSearch(const CyclicChart &input):chart(input){
        const auto &a=chart.a;
        for(int i=0;i<degree;++i)for(int j=0;j<degree;++j)if(i!=j)
            for(int k=0;k<degree;++k)if(i!=k&&j!=k)
                ++h[i][j][(a[i][k]+a[k][j])%q];
    }
    StarMove center_search(int w) const {
        StarMove best;
        auto &a=chart.a;
        const Mask live=((Mask(1)<<degree)-1) ^ (Mask(1)<<w);
        for(int t=1;t<q;++t) {
            std::array<Mask,degree> after{};
            std::array<int,degree> row{};
            std::array<std::array<int,degree>,degree> weights{},correction{};
            for(int i=0;i<degree;++i)if(i!=w){
                after[i]=Mask(1)<<i;
                for(int j=0;j<degree;++j)if(j!=w&&j!=i) {
                    int phase=(a[w][j]-a[w][i]+q)%q;
                    int next=(phase-t+q)%q;
                    if(next==a[i][j])after[i]|=Mask(1)<<j;
                    weights[i][j]=h[i][j][next]-h[i][j][phase]+1;
                    row[i]+=weights[i][j];
                }
            }
            for(int i=0;i<degree;++i)for(int j=0;j<i;++j)
                correction[i][j]=correction[j][i]=weights[i][j]+weights[j][i];
            for(int k=0;k<degree;++k)for(int i=0;i<degree;++i)
                if((after[i]>>k)&1)after[i]|=after[k];
            auto evaluate=[&](Mask chosen){
                int change=0;
                for(Mask first=chosen;first;first &= first-1){
                    int i=__builtin_ctzll(first);
                    change+=row[i];
                    for(Mask second=first&(first-1);second;second&=second-1)
                        change-=correction[i][__builtin_ctzll(second)];
                }
                if(change<best.delta)best={w,t,change,chosen};
            };
            for(int i=0;i<degree;++i)if(i!=w){
                evaluate(after[i]);
                Mask predecessors=0;
                for(int j=0;j<degree;++j)if(after[j]&(Mask(1)<<i))predecessors|=Mask(1)<<j;
                evaluate(live ^ predecessors);
            }
        }
        return best;
    }
    StarMove best_move() const {
        StarMove best;
        for(int w=0;w<degree;++w){
            auto candidate=center_search(w);
            if(candidate.delta<best.delta)best=candidate;
        }
        return best;
    }
};

// Minimize the full star's physical square cost; search trials are private,
// and only an exact improvement over the starting chart is installed.
struct StarWord {
    static constexpr int q=degree-1;
    using Word=std::array<int,degree>;
    std::array<std::array<std::array<int,q>,degree>,degree> cost{};
    Word start{},best{};
    int center, best_delta=0;

    StarWord(const CyclicChart &chart, int w):center(w){
        auto &a=chart.a;
        start=a[w];best=start;
        for(int i=0;i<degree;++i)if(i!=w)for(int j=0;j<degree;++j)if(j!=i&&j!=w){
            for(int k=0;k<degree;++k)if(k!=i&&k!=j&&k!=w)
                ++cost[i][j][(a[i][k]+a[k][j])%q];
            cost[i][j][a[i][j]]=5000;
        }
    }
    int move_cost(const Word &pos,int i,int fresh){
        int delta=0;
        for(int j=0;j<degree;++j)if(j!=i&&j!=center)
            delta += cost[i][j][(pos[j]-fresh+q)%q]-cost[i][j][(pos[j]-pos[i]+q)%q];
        return delta;
    }
    void solve(int restarts){
        for(int r=0;r<restarts;++r){
            Word now = r%3==0 ? best : start;
            int current = r%3==0 ? best_delta : 0;
            for(int t=0;t<22000;++t){
                int i=random_below(q);if(i>=center)++i;
                int target=random_below(q);
                int change=move_cost(now,i,target);
                int step = (21999-t)*25/22000;
                // Fixed integer thresholds avoid dependence on libm.
                if(change>0){
                    if(!step || change>16 || random_below(1000)>step*33/(1+change*change))continue;
                }
                if(current+change>180)continue;
                now[i]=target;current+=change;
                if(current<best_delta){best_delta=current;best=now;}
            }
        }
    }
};

void certify_trap(const CyclicChart &input) {
    CyclicChart chart=input;
    using Profile=std::array<int,56>;
    using Table=std::array<std::array<Profile,degree>,degree>;
    auto paths=std::make_unique<CutSearch>(chart);
    auto delta=std::make_unique<Table>();
    const auto &a=chart.a;
    for(int w=0;w<degree;++w)for(int i=0;i<degree;++i)if(w!=i){
        Profile cost{};std::array<bool,56> forbid{};chart.profile(w,i,cost,forbid);
        for(int x=0;x<56;++x){
            (*delta)[w][i][x]=cost[x]-cost[a[w][i]];
            if(x!=a[w][i]&&!forbid[x])assert((*delta)[w][i][x]>0);
        }
    }
    int winners=0;
    std::array<int,56> choices_i{},choices_j{};
    for(int w=0;w<degree;++w)for(int i=0;i<degree;++i)if(i!=w)
        for(int j=0;j<i;++j)if(j!=w){
            int x=a[w][i],y=a[w][j],old=(y-x+56)%56;
            int ci=0,cj=0;
            for(int t=0;t<56;++t){
                if(t!=x && paths->h[w][i][t]==(t==(a[w][j]+a[j][i])%56)) choices_i[ci++]=t;
                if(t!=y && paths->h[w][j][t]==(t==(a[w][i]+a[i][j])%56)) choices_j[cj++]=t;
            }
            auto h=paths->h[i][j];
            --h[old];
            for(int v=0;v<ci;++v)for(int z=0;z<cj;++z) {
                int u=choices_i[v],t=choices_j[z],s=(t-u+56)%56;
                if(s==a[i][j])continue;
                int d=(*delta)[w][i][u]+(*delta)[w][j][t]
                     +h[s]-h[(y-u+56)%56]-h[(t-x+56)%56]+h[old];
                if(d<0){
                    assert(d==-1);
                    assert((w==38&&i==33&&j==19&&u==45&&t==0)
                        || (w==46&&i==15&&j==11&&u==52&&t==32));
                    ++winners;
                }
            }
        }
    assert(winners==2);
    std::cout<<"strict individual board minima 1596; improving two-board words "<<winners<<std::endl;
}
