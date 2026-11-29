// A two-sheet trade at one branch. The triangle mask is exact; the choice of
// a cut among legal components is heuristic, while every accepted gain is exact.
constexpr int leaves = d*q;
class CoupledTrades {
    std::vector<uint8_t> codegree = std::vector<uint8_t>(leaves*leaves);
    struct DSU {
        std::array<int,q> parent;
        DSU() {std::iota(parent.begin(),parent.end(),0);}
        int find(int a) {return parent[a]==a ? a : parent[a]=find(parent[a]);}
        void unite(int a,int b) {a=find(a); b=find(b); if(a!=b) parent[a]=b;}
    };
    int get(int a,int b) const {return codegree[a*leaves+b];}
    void add(int a,int b,int sign) {
        codegree[a*leaves+b]+=sign; codegree[b*leaves+a]+=sign;
    }
public:
    CoupledTrades() {
        for (int i=0;i<d;++i) for(int x=0;x<q;++x) {
            std::vector<int> nbr;
            for(int j=0;j<d;++j) if(i!=j) nbr.push_back(j*q+strip[i][j][x]);
            for(int b=1;b<q;++b)for(int a=0;a<b;++a)add(nbr[a],nbr[b],1);
        }
    }
    struct Move {int gain=0, width=0;};
    Move trade(int center,int x,int y) {
        std::array<int,q> branch, a,b;
        for (int j=0,k=0;j<d;++j) if(j!=center) {
            branch[k]=j; a[k]=j*q+strip[center][j][x]; b[k]=j*q+strip[center][j][y]; ++k;
        }
        DSU dsu;
        for(int h=0;h<q;++h)for(int k=h+1;k<q;++k){
            const Row& p=strip[branch[h]][branch[k]];
            if(p[a[h]%q]==b[k]%q || p[b[h]%q]==a[k]%q) dsu.unite(h,k);
        }
        std::array<int,q> label{}, number{};
        number.fill(-1);
        int m=0;
        for(int h=0;h<q;++h){
            int r=dsu.find(h);
            if(number[r]==-1)number[r]=m++;
            label[h]=number[r];
        }
        if(m<2)return {};
        Grid w{};
        for(int h=0;h<q;++h)for(int k=h+1;k<q;++k){
            int u=label[h],v=label[k];
            if(u==v)continue;
            int delta=get(a[h],a[k])+get(b[h],b[k])-2-get(a[h],b[k])-get(b[h],a[k]);
            w[u][v]+=delta; w[v][u]+=delta;
        }
        // Exact gains for every one- or two-component cut, then greedy bit flips.
        std::array<int,q> sums{};
        for(int u=0;u<m;++u)for(int v=0;v<m;++v)sums[u]+=w[u][v];
        int gain=0;
        uint64_t mask=0;
        for(int u=0;u<m;++u) {
            if(sums[u]>gain){gain=sums[u];mask=uint64_t(1)<<u;}
            for(int v=0;v<u;++v){
                int delta=sums[u]+sums[v]-2*w[u][v];
                if(delta>gain){gain=delta;mask=(uint64_t(1)<<u)|(uint64_t(1)<<v);}
            }
        }
        if(!gain)return {};
        for(;;) {
            int best=0,pos=-1;
            for(int u=0;u<m;++u){
                int change=0;
                for(int v=0;v<m;++v)change+=((mask>>u)^(mask>>v))&1 ? -w[u][v]:w[u][v];
                if(change>best){best=change;pos=u;}
            }
            if(!best)break;
            mask^=uint64_t(1)<<pos; gain+=best;
        }
        int width=0;
        std::array<bool,q> moving{};
        for(int h=0;h<q;++h){moving[h]=(mask>>label[h])&1;width+=moving[h];}
        if(2*width>q){for(auto& entry:moving)entry=!entry;width=q-width;}
        int sx=center*q+x, sy=center*q+y;
        for(int h=0;h<q;++h)for(int k=h+1;k<q;++k)if(moving[h]!=moving[k]) {
            add(a[h],a[k],-1);add(b[h],b[k],-1);add(a[h],b[k],1);add(b[h],a[k],1);
        }
        for(int h=0;h<q;++h) if(moving[h]) {
            int j=branch[h], ah=a[h]%q,bh=b[h]%q;
            for(int k=0;k<d;++k)if(k!=center&&k!=j) {
                int aw=k*q+strip[j][k][ah], bw=k*q+strip[j][k][bh];
                add(sx,aw,-1);add(sy,aw,1);add(sy,bw,-1);add(sx,bw,1);
            }
            std::swap(strip[center][j][x],strip[center][j][y]);
            std::swap(strip[j][center][ah],strip[j][center][bh]);
        }
        return {gain,width};
    }
};
