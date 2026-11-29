// Exact 8127 -> 8129 search over specified strong components, with all other sites singleton.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <string>
#include <vector>

using Word = std::uint64_t;
using Count = std::int64_t;
using Local = std::array<int,4>;  // Last of first run, first and last of middle, first of final.
struct Block {
    int size;
    Count h=0, two_run=0, deletion=0;
    unsigned arc_mask=0;
    std::vector<Local> paths;
    explicit Block(const std::vector<unsigned>& rows) : size(rows.size()) {
        int edge=0;
        for(int i=0;i<size;++i)for(int j=i+1;j<size;++j,++edge)
            if(rows[i]>>j&1)arc_mask|=1u<<edge;
        std::vector<Count> heights(1u<<size);
        heights[0]=1;
        for(unsigned mask=1;mask<heights.size();++mask) {
            std::vector<int> sites;
            for(int i=0;i<size;++i)if(mask>>i&1)sites.push_back(i);
            do {
                bool directed=true;
                for(int i=1;i<static_cast<int>(sites.size());++i)
                    directed &= (rows[sites[i-1]]>>sites[i])&1;
                heights[mask]+=directed;
            } while(std::next_permutation(sites.begin(),sites.end()));
        }
        unsigned whole=(1u<<size)-1;
        h=heights[whole];
        deletion=heights[whole^1];
        Count parity=0;
        for(unsigned mask=0;mask<=whole;++mask) {
            Count mass=heights[mask]*heights[whole^mask];
            two_run+=mass;
            parity+=(__builtin_popcount(mask)&1)?-mass:mass;
        }
        assert(parity==0);
        for(int i=1;i<size;++i)deletion=std::min(deletion,heights[whole^(1u<<i)]);
        std::vector<int> order(size);
        std::iota(order.begin(),order.end(),0);
        do {
            for(int l=0;l<=size;++l) for(int r=l;r<=size;++r) {
                bool ok=true;
                for(int j=1;j<size;++j) {
                    if(j!=l && j!=r && !(rows[order[j-1]]>>order[j]&1)) ok=false;
                }
                if(ok) paths.push_back({l?order[l-1]:-1,l<r?order[l]:-1,
                                        l<r?order[r-1]:-1,r<size?order[r]:-1});
            }
        } while(std::next_permutation(order.begin(),order.end()));
    }
};
const Block single({0}), cyclic({2,4,1}), square({6,12,8,1});
const Block five_a({16,1,3,7,14}), five_b({20,1,2,7,14});

const Block four5a({24,1,3,6,14}),four5b({16,9,3,5,14}),four5c({18,8,3,5,14});
const Block four6a({32,1,3,7,15,30}),four6b({36,1,2,7,15,30}),
            four6d({38,8,2,5,15,30});

struct Heights {Count empty, occupied;};
struct Exterior {
    std::vector<const Block*> blocks;
    std::array<int,40> start{},end{};
    int n=0;
    explicit Exterior(const std::vector<const Block*>& seq) : blocks(seq) {
        for(auto block:blocks) {
            for(int i=n;i<n+block->size;++i) {start[i]=n;end[i]=n+block->size-1;}
            n+=block->size;
        }
        assert(n<40);
    }
    Heights runs(Word a,Word b) const {
        Count state[3][3][2]={};
        state[0][0][0]=1;
        int i=0;
        for(auto block:blocks) {
            Count next[3][3][2]={};
            if(block->size==1) {
                int x=a>>i&1,y=b>>i&1;
                for(int l=0;l<3;++l) for(int m=0;m<3;++m) for(int r=0;r<2;++r) {
                    Count v=state[l][m][r];
                    next[1+x][m][r]+=v;
                    if(m||x) next[l][1+y][r]+=v;
                    if(r||y) next[l][m][1]+=v;
                }
            } else for(auto [lf,mf,ml,rf]:block->paths) {
                int ls=lf<0?-1:1+(a>>(i+lf)&1);
                int ms=ml<0?-1:1+(b>>(i+ml)&1);
                bool middle_start=mf<0 || (a>>(i+mf)&1);
                bool right_start=rf<0 || (b>>(i+rf)&1);
                for(int l=0;l<3;++l) for(int m=0;m<3;++m) for(int r=0;r<2;++r) {
                    if((middle_start||m) && (right_start||r))
                        next[ls<0?l:ls][ms<0?m:ms][rf<0?r:1]+=state[l][m][r];
                }
            }
            for(int l=0;l<3;++l) for(int m=0;m<3;++m) for(int r=0;r<2;++r)
                state[l][m][r]=next[l][m][r];
            i+=block->size;
        }
        Heights h{};
        for(int l=0;l<2;++l) for(int r=0;r<2;++r) {
            h.empty+=state[l][0][r]; h.occupied+=state[l][1][r];
        }
        return h;
    }
};

using Part=std::pair<Count,Word>;
bool search(const Exterior& ext) {
    int n=ext.n;
    Word full=(Word{1}<<n)-1;
    int first=ext.end[0]+1,last=ext.start[n-1];
    int last_block=static_cast<int>(ext.blocks.size())-1;
    Count baseline=1;for(auto block:ext.blocks)baseline*=block->h;
    auto possible_inversion=[&](int left,int right){
        if(left==right)return true;
        Count mass=ext.blocks[left]->deletion*ext.blocks[right]->deletion;
        if(right==left+1)mass*=2;
        for(int i=0;i<=last_block;++i){
            if(i<left || i>right)mass*=ext.blocks[i]->h;
            else if(left<i && i<right)mass*=ext.blocks[i]->two_run;
        }
        return baseline+mass<=8127;
    };
    bool separated=!possible_inversion(0,last_block);
    int avar=n,bstart=0;
    if(separated) {
        avar=0;bstart=n;
        bool opposite=false;
        int pos=0;
        for(int i=0;i<=last_block;++i) {
            bool l=possible_inversion(0,i),r=possible_inversion(i,last_block);
            if(l)avar=pos+ext.blocks[i]->size;
            if(r)bstart=std::min(bstart,pos);
            if(l&&r)opposite=true;
            pos+=ext.blocks[i]->size;
        }
        if(!opposite)return false;
    }
    Word first_mask=(Word{1}<<first)-1, last_mask=full^((Word{1}<<last)-1);
    // Initial layer of fixed outgoing bits. Enumerate the free prefix by Gray code.
    Word a=full^((Word{1}<<avar)-1);
    auto gain=[&](Word u,Word v){return ext.runs(v,u).empty-ext.runs(u,v).empty;};
    auto one_port=[&](Word u){
        auto x=ext.runs(u,0),y=ext.runs(0,u);
        return x.empty+x.occupied+y.occupied;
    };
    Count no_port=one_port(0), ah=one_port(a), linear[40]={};
    Count mixed[40][40]={},slope[40][40]={};
    std::array<Count,40> w{};
    for(int i=0;i<n;++i) {
        Word bit=Word{1}<<i;
        w[i]=-gain(0,bit)/2;
        linear[i]=one_port(bit)-no_port;
        for(int j=0;j<i;++j) {
            Word other=Word{1}<<j;
            mixed[i][j]=mixed[j][i]=one_port(bit|other)-no_port-linear[i]-linear[j];
        }
        for(int j=0;j<n;++j) {
            Word other=Word{1}<<j;
            slope[i][j]=(gain(other,0)-gain(other,bit))/2-w[i];
        }
        for(Word rem=a;rem;rem&=rem-1) w[i]+=slope[i][__builtin_ctzll(rem)];
    }
    Word free_b=full^((Word{1}<<bstart)-1);
    std::vector<Word> triangular;
    for(int i=0;i<n;++i) if(ext.start[i]==i && ext.end[i]-i==2)
        triangular.push_back(Word{7}<<i);
    for(Word row=0;row<(Word{1}<<avar);++row) {
        if(row) {
            int j=__builtin_ctzll(row);
            a^=Word{1}<<j;
            int sign=(a>>j&1)?1:-1;
            Count delta=linear[j];
            for(Word rem=a;rem;rem&=rem-1) delta+=mixed[j][__builtin_ctzll(rem)];
            ah+=sign*delta;
            for(int i=0;i<n;i++)w[i]+=sign*slope[i][j];
        }
        if(!(a&first_mask) || ah>8127) continue;
        Count target=0;
        for(Word rem=a;rem;rem&=rem-1) target+=w[__builtin_ctzll(rem)];
        std::vector<Word> required;
        bool possible=true;
        for(Word triangle:triangular) if(!(a&triangle) || (a&triangle)==triangle) {
            if(!(triangle&free_b)){possible=false;break;}
            required.push_back(triangle);
        }
        if(!possible)continue;
        Count available=0;
        for(int j=bstart;j<n;++j)available+=w[j];
        if(target>available+1)continue;
        bool complement=target>available-target;
        Count budget=complement?available-target:target;
        // Every weight is positive. Discard individually unaffordable bits before
        // generating either half of the subset-sum table.
        std::vector<int> active;
        for(int i=bstart;i<n;++i)if(w[i]<=budget+1)active.push_back(i);
        auto subsets=[&](int begin,int length){
            std::vector<Part> table{{0,0}};
            for(int t=begin;t<begin+length;++t){
                int j=active[t];
                auto old=table.size();
                for(std::size_t k=0;k<old;++k){
                    Count mass=table[k].first+w[j];
                    if(mass<=budget+1)table.push_back({mass,table[k].second|(Word{1}<<j)});
                }
            }
            return table;
        };
        int half=active.size()/2;
        auto low=subsets(0,half),high=subsets(half,active.size()-half);
        std::sort(low.begin(),low.end());
        for(auto [mass,mask]:high) for(int sign:{-1,1}) {
            Count need=budget+(complement?sign:-sign)-mass;
            auto it=std::lower_bound(low.begin(),low.end(),Part{need,0});
            for(;it!=low.end() && it->first==need;++it) {
                Word b=(mask|it->second)^(complement?free_b:0);
                if((a&b&last_mask)==last_mask || ((b&first_mask) && a>=b)) continue;
                bool splits=true;
                for(Word triangle:required)if(!(b&triangle)||(b&triangle)==triangle)splits=false;
                if(!splits)continue;
                Heights x=ext.runs(a,b),y=ext.runs(b,a);
                assert(y.empty-x.empty==2*sign);
                Count center=x.occupied+y.occupied+(x.empty+y.empty)/2;
                if(center==8128) {
                    std::printf("8128 witness masks %llu %llu; component sizes",(unsigned long long)(sign==1?a:b),(unsigned long long)(sign==1?b:a));
                    for(auto block:ext.blocks)std::printf(" %d",block->size);
                    std::puts(""); return true;
                }
            }
        }
    }
    return false;
}

bool place(const std::vector<const Block*>& shapes,int i,int singletons,
           std::vector<const Block*>& seq) {
    if(i==static_cast<int>(shapes.size())) {
        seq.insert(seq.end(),singletons,&single);
        bool hit=search(Exterior(seq));
        seq.resize(seq.size()-singletons);
        return hit;
    }
    for(int gap=0;gap<=singletons;++gap) {
        seq.insert(seq.end(),gap,&single);seq.push_back(shapes[i]);
        bool hit=place(shapes,i+1,singletons-gap,seq);
        seq.resize(seq.size()-gap-1);
        if(hit)return true;
    }
    return false;
}

struct Mode {
    std::string name;
    std::vector<const Block*> blocks;
    int order_bound() const {
        std::vector<int> sizes{1,1,1};
        for(auto b:blocks)sizes.push_back(b->size);
        std::sort(sizes.rbegin(),sizes.rend());
        return 24+sizes[0]+sizes[1]+sizes[2];
    }
};

int main(int argc,char** argv) {
    const std::vector<Mode> modes{
        {"triangle",{&cyclic}},{"square",{&square}},{"two-triangles",{&cyclic,&cyclic}},
        {"five-a",{&five_a}},{"five-b",{&five_b}},{"square-triangle",{&square,&cyclic}},
        {"three-triangles",{&cyclic,&cyclic,&cyclic}},
        {"four5a",{&four5a}},{"four5b",{&four5b}},{"four5c",{&four5c}},
        {"four6a",{&four6a}},{"four6b",{&four6b}},{"four6d",{&four6d}},
        {"five-a-triangle",{&five_a,&cyclic}},{"five-b-triangle",{&five_b,&cyclic}},
        {"two-squares",{&square,&square}},
        {"square-two-triangles",{&square,&cyclic,&cyclic}},
        {"triangle-square-triangle",{&cyclic,&square,&cyclic}},
        {"four-triangles",{&cyclic,&cyclic,&cyclic,&cyclic}}
    };
    std::string choice=argc>1?argv[1]:"triangle";
    if(choice=="--masks"){
        if(argc<4)return 2;
        int n=std::stoi(argv[2]);
        if(n<1 || n>10)return 2;
        std::vector<Block> blocks;
        for(int k=3;k<argc;++k){
            unsigned size,mask;
            if(std::sscanf(argv[k],"%u:%u",&size,&mask)!=2 || size<3 || size>7)return 2;
            std::vector<unsigned> rows(size);
            for(unsigned i=0,e=0;i<size;++i)for(unsigned j=i+1;j<size;++j,++e){
                if(mask>>e&1)rows[i]|=1u<<j;else rows[j]|=1u<<i;
            }
            blocks.emplace_back(rows);
        }
        std::vector<const Block*> shapes,seq;
        for(auto& b:blocks){shapes.push_back(&b);n-=b.size;}
        if(n<0)return 0;
        return place(shapes,0,n,seq)?1:0;
    }
    if(choice=="--catalog"){
        for(auto& mode:modes){
            std::printf("%s %d",mode.name.c_str(),mode.order_bound());
            for(auto b:mode.blocks)std::printf(" %d:%u",b->size,b->arc_mask);
            std::puts("");
        }
        return 0;
    }
    if(choice=="--positive"){
        Block seven({62,124,56,48,32,64,29});
        const Exterior ext({&single,&single,&single,&seven});
        auto x=ext.runs(2593&1023,984),y=ext.runs(984,2593&1023);
        // Compare the known order-twelve crossing using the same block transfer.
        assert(x.occupied+y.occupied+x.empty==8127);
        assert(x.occupied+y.occupied+y.empty==8129);
        std::puts("Positive control: 8127 -> 8129");
        return 0;
    }
    for(auto& mode:modes)if(mode.name==choice){
        int lower=argc>2?std::stoi(argv[2]):0;
        int upper=argc>3?std::stoi(argv[3]):mode.order_bound();
        if(lower<0 || upper>mode.order_bound())return 2;
        int minimal=0;for(auto block:mode.blocks)minimal+=block->size;
        for(int n=std::max(lower,minimal);n<=upper;++n) {
            std::vector<const Block*> seq;
            if(place(mode.blocks,0,n-minimal,seq))return 1;
            std::printf("%s: no hit at exterior order %d\n",mode.name.c_str(),n);std::fflush(stdout);
        }
        return 0;
    }
    return 2;
}
