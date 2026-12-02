// Exact single-arc switch spectrum for literal -17 shadow windows.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using Count = std::int64_t;
constexpr int q = 65537;
constexpr int z = 61090;
constexpr std::array<Count,2> targets = {65537,458759};

void require(bool ok,const char* why) {
    if (!ok) throw std::runtime_error(why);
}

std::vector<int> points(int n,int u) {
    std::vector<int> v(n);
    for (int& x:v) {
        x=u;
        u=static_cast<Count>(u)*z%q;
    }
    return v;
}

std::vector<unsigned> rows(const std::vector<int>& v) {
    int n=v.size();
    std::vector<unsigned> result(n);
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) {
        int gap=(v[j]-v[i]+q)%q;
        if (gap>0 && gap<=q/2) result[i]|=1u<<j;
    }
    return result;
}

int markings(const std::vector<int>& v) {
    int n=v.size();
    std::vector<int> order(n);
    std::iota(order.begin(),order.end(),0);
    std::sort(order.begin(),order.end(),[&](int i,int j){return 2*v[i]%q<2*v[j]%q;});
    int mask=0;
    for (int i=0;i<n;++i) {
        int hi=2*v[order[i]]>=q, hj=2*v[order[(i+1)%n]]>=q;
        mask|=(hi^hj^(i==n-1))<<i;
    }
    return mask;
}

int bracelet(int n,int word) {
    int mirror=0,full=(1<<n)-1;
    for (int i=0;i<n;++i) mirror|=((word>>i)&1)<<(n-1-i);
    int smallest=word;
    for (int i=0;i<n;++i) {
        smallest=std::min({smallest,word,mirror});
        word=((word<<1)&full)|(word>>(n-1));
        mirror=((mirror<<1)&full)|(mirror>>(n-1));
    }
    return smallest;
}

struct EndpointDP {
    int n,full;
    std::vector<Count> end,start;
    Count height=0;
    explicit EndpointDP(const std::vector<unsigned>& out):
        n(out.size()),full((1<<n)-1),end((full+1)*n),start((full+1)*n) {
        for (unsigned mask=1;mask<=static_cast<unsigned>(full);++mask) {
            for (unsigned s=mask;s;s&=s-1) {
                int i=__builtin_ctz(s);
                unsigned prev=mask^(1u<<i);
                Count a=prev==0,b=a;
                for (unsigned r=prev & ~out[i];r;r&=r-1) a+=end[prev*n+__builtin_ctz(r)];
                for (unsigned r=prev & out[i];r;r&=r-1) b+=start[prev*n+__builtin_ctz(r)];
                end[mask*n+i]=a;
                start[mask*n+i]=b;
            }
        }
        height=std::accumulate(end.begin()+full*n,end.end(),Count(0));
        require(height==std::accumulate(start.begin()+full*n,start.end(),Count(0)),
                "endpoint sums disagree");
    }
    std::vector<Count> contacts() const {
        std::vector<Count> use(n*n);
        for (int mask=1;mask<full;++mask) {
            unsigned rest=full^mask;
            for (unsigned s=mask;s;s&=s-1) {
                int i=__builtin_ctz(s);
                Count a=end[mask*n+i];
                if (!a) continue;
                for (unsigned t=rest;t;t&=t-1) {
                    int j=__builtin_ctz(t);
                    use[n*i+j]+=a*start[rest*n+j];
                }
            }
        }
        return use;
    }
};


// With a transitive module, ordinary chain vertices choose among the gaps
// between an ordering of the exceptional vertices. Fixed endpoints of a
// changed arc join the exceptions, so every gap still accepts a chain interval.
using Wide=__int128_t;

unsigned largest_chain(const std::vector<int>& v) {
    int n=v.size(),w=markings(v);
    std::vector<int> order(n);
    std::iota(order.begin(),order.end(),0);
    std::sort(order.begin(),order.end(),[&](int i,int j){return 2*v[i]%q<2*v[j]%q;});
    unsigned longest=0;
    for(int i=0;i<n;++i) if(w>>i&1) {
        unsigned group=0;
        for(int k=1;k<=n;++k) {
            int j=(i+k)%n;
            group|=1u<<order[j];
            if(w>>j&1) break;
        }
        if(__builtin_popcount(group)>__builtin_popcount(longest)) longest=group;
    }
    return longest;
}

Wide chain_height(const std::vector<unsigned>& out,unsigned chain) {
    int n=out.size();
    unsigned full=(1u<<n)-1;
    std::vector<int> ports;
    for(unsigned p=full^chain;p;p&=p-1) ports.push_back(__builtin_ctz(p));
    int k=ports.size();
    Wide total=0;
    do {
        unsigned mandatory=0;
        std::vector<unsigned> compatible(n);
        bool impossible=false;
        for(int g=0;g<=k;++g) {
            unsigned allowed=chain;
            if(g) allowed&=out[ports[g-1]];
            if(g<k) allowed&=~out[ports[g]];
            if(g && g<k && !(out[ports[g-1]]>>ports[g]&1)) {
                if(!allowed) {impossible=true;break;}
                mandatory|=1u<<g;
            }
            for(unsigned b=allowed;b;b&=b-1)
                compatible[__builtin_ctz(b)]|=1u<<g;
        }
        if(impossible) continue;
        for(unsigned omit=mandatory;;omit=(omit-1)&mandatory) {
            Wide ways=1;
            for(unsigned b=chain;b && ways;b&=b-1)
                ways*=__builtin_popcount(compatible[__builtin_ctz(b)]&~omit);
            total+=(__builtin_popcount(omit)%2)?-ways:ways;
            if(!omit) break;
        }
    } while(std::next_permutation(ports.begin(),ports.end()));
    return total;
}

void sparse(int first,int last,int max_outside) {
    require(first>=7 && first<=last && last<=30 && max_outside<=5 && max_outside>=0,
            "sparse mode: n=7..30 and at most five outside the largest transitive block");
    for(int n=first;n<=last;++n) {
        std::map<int,int> representatives;
        for(int d=1;d<=q/2;++d) {
            auto v=points(n,d);
            if(n-__builtin_popcount(largest_chain(v))<=max_outside)
                representatives.emplace(bracelet(n,markings(v)),d);
        }
        std::array<int,2> hits{},drops{};
        for(auto [w,d]:representatives) {
            auto v=points(n,d);
            auto out=rows(v);
            unsigned bulk=largest_chain(v);
            Wide base=chain_height(out,bulk);
            bool internal_impossible=(__builtin_popcount(bulk)>=20 && __builtin_popcount(w)>1);
            for(int i=0;i<n;++i) for(int j=0;j<n;++j) if(out[i]>>j&1) {
                unsigned edit=(1u<<i)|(1u<<j);
                if(internal_impossible && (bulk&edit)) continue;
                auto revised=out;
                revised[i]^=1u<<j;revised[j]^=1u<<i;
                Wide count=chain_height(revised,bulk&~edit);
                if(n<=8) require(count==EndpointDP(revised).height,"chain-gap crosscheck");
                for(int t=0;t<2;++t) if(count==targets[t]) {
                    ++hits[t];
                    drops[t]+=count<base;
                    if(hits[t]<=2 || (count<base && drops[t]<=2))
                        std::cout<<"sparse hit n="<<n<<" word="<<w<<" d="<<d
                            <<" arc="<<i<<"->"<<j<<" target="<<targets[t]
                            <<" drop="<<(count<base)<<'\n';
                }
            }
        }
        std::cout<<"sparse n="<<n<<" max_outside="<<max_outside<<" types="<<representatives.size()
                 <<" prime="<<hits[0]<<"/"<<drops[0]<<" sevenprime="<<hits[1]<<"/"<<drops[1]<<std::endl;
    }
}


std::vector<unsigned> from_word(int n,int w) {
    std::vector<unsigned> out(n);
    std::vector<int> signs(n);
    for(int j=1;j<n;++j) signs[j]=signs[j-1]^((w>>(j-1))&1);
    for(int i=0;i<n;++i) for(int j=0;j<n;++j) if(i!=j &&
            (int(i<j)^signs[i]^signs[j])) out[i]|=1u<<j;
    return out;
}

int delete_site(int n,int w,int i) {
    unsigned full=(1u<<n)-1,x=w;
    // Rotate vertex i to the last position, then merge its incident edges.
    int shift=n-1-i;
    x=((x<<shift)&full)|(x>>(n-shift));
    int keep=(1<<(n-2))-1;
    return (x&keep)|((((x>>(n-2))^(x>>(n-1)))&1)<<(n-2));
}

class InheritedBound {
    std::vector<std::unordered_map<int,bool>> cache;
public:
    explicit InheritedBound(int n):cache(n+1) {}
    bool high(int n,int w) {
        if(n<=11) return false;
        w=bracelet(n,w);
        if(auto hit=cache[n].find(w);hit!=cache[n].end()) return hit->second;
        for(int i=0;i<n;++i) if(high(n-1,delete_site(n,w,i))) return cache[n][w]=true;
        return cache[n][w]=(EndpointDP(from_word(n,w)).height>targets[1]);
    }
};

void filtered(int first,int last) {
    require(first>=12 && first<=last && last<=21,"filtered mode supports orders 12..21");
    InheritedBound bound(last);
    for(int n=first;n<=last;++n) {
        std::map<int,int> shapes;
        for(int d=1;d<=q/2;++d)
            shapes.emplace(bracelet(n,markings(points(n,d))),d);
        int survivors=0;
        std::array<int,2> hit{},drop{};
        for(auto [w,d]:shapes) {
            int low=0;
            for(int i=0;i<n;++i) low+=!bound.high(n-1,delete_site(n,w,i));
            if(low<2) continue;
            ++survivors;
            auto out=rows(points(n,d));EndpointDP dp(out);
            auto use=dp.contacts();
            for(int i=0;i<n;++i) for(int j=0;j<n;++j) if(out[i]>>j&1) {
                auto h=dp.height-use[i*n+j]+use[j*n+i];
                for(int t=0;t<2;++t) if(h==targets[t]) {
                    ++hit[t];drop[t]+=dp.height>h;
                    if(hit[t]<=2 || (dp.height>h && drop[t]<=2))
                        std::cout<<"filtered hit n="<<n<<" d="<<d<<" "<<i<<"->"<<j
                                  <<" "<<dp.height<<"->"<<h<<'\n';
                }
            }
        }
        std::cout<<"filtered n="<<n<<" shapes="<<shapes.size()<<" survivors="<<survivors
                 <<" prime="<<hit[0]<<"/"<<drop[0]<<" sevenprime="<<hit[1]<<"/"<<drop[1]<<std::endl;
    }
}

// Coefficient of r^b for b interchangeable sites in a nonempty transitive module.
// force_left/right require those two exceptional sites to be adjacent in the full path.
std::vector<int> gap_coefficients(const std::vector<unsigned>& out,unsigned bulk,int left,int right) {
    int ordinary=__builtin_ctz(bulk),n=out.size();
    std::vector<int> ports;
    for(int i=0;i<n;++i) if(!(bulk>>i&1)) ports.push_back(i);
    std::vector<int> coeff(ports.size()+2);
    do {
        bool permitted=true,seen=(left<0);
        unsigned good=0,mandatory=0;
        for(int g=0;g<=static_cast<int>(ports.size());++g) {
            int x=g?ports[g-1]:-1,y=g<static_cast<int>(ports.size())?ports[g]:-1;
            bool forced=left>=0 && x==left && y==right;
            seen|=forced;
            bool allowed=(x<0 || (out[x]>>ordinary&1)) &&
                         (y<0 || (out[ordinary]>>y&1)) && !forced;
            bool needed=x>=0 && y>=0 && !(out[x]>>y&1);
            if(needed && !allowed) {permitted=false;break;}
            if(allowed) good|=1u<<g;
            if(needed) mandatory|=1u<<g;
        }
        if(permitted && seen) for(unsigned skip=mandatory;;skip=(skip-1)&mandatory) {
            coeff[__builtin_popcount(good&~skip)]+=(__builtin_popcount(skip)%2)?-1:1;
            if(!skip) break;
        }
    } while(std::next_permutation(ports.begin(),ports.end()));
    while(!coeff.empty() && !coeff.back()) coeff.pop_back();
    return coeff;
}

void verify_polynomial(int n,int d,unsigned bulk,int i,int j,
                       std::vector<int> old,std::vector<int> revised,
                       std::vector<int> lost,std::vector<int> gained) {
    auto out=rows(points(n,d));
    for(int k=0;k<n;++k) if(!(bulk>>k&1))
        require((out[k]&bulk)==0 || (out[k]&bulk)==bulk,"ordinary sites must form a module");
    require(gap_coefficients(out,bulk,-1,-1)==old &&
            gap_coefficients(out,bulk,i,j)==lost,"old gap polynomial");
    out[i]^=1u<<j;out[j]^=1u<<i;
    require(gap_coefficients(out,bulk,-1,-1)==revised &&
            gap_coefficients(out,bulk,j,i)==gained,"edited gap polynomial");
}

void strict_witness() {
    unsigned rise=(1u<<17)-1;
    for(int i:{8,13,11,7,6}) rise^=1u<<i;
    unsigned drop=((1u<<18)-1)^(1u<<16)^(1u<<9)^(1u<<1);
    verify_polynomial(17,219,rise,8,6,{0,-1,12},{-2,1,16},{0,0,2},{-2,2,6});
    verify_polynomial(18,4737,drop,9,16,{-1,-1,3},{0,1,2},{0,-1,1},{1,1});
    auto rising=rows(points(17,219));
    EndpointDP up(rising);auto rising_uses=up.contacts();
    require((rising[8]>>6&1) && up.height==49151 && rising_uses[8*17+6]==8192 &&
            rising_uses[6*17+8]==24578,"upward source");
    rising[8]^=1u<<6;rising[6]^=1u<<8;
    require(EndpointDP(rising).height==65537,"upward target");
    auto out=rows(points(18,4737));
    EndpointDP dp(out);
    auto uses=dp.contacts();
    int i=9,j=16;
    require((out[i]>>j&1) && dp.height==98303 &&
            uses[i*18+j]==32767 && uses[j*18+i]==1,"strict upper");
    out[i]^=1u<<j;out[j]^=1u<<i;
    require(EndpointDP(out).height==65537,"literal edited height");
    int exact_phase=0;
    for(int d=1;d<q;++d) exact_phase+=rows(points(18,d))==out;
    require(exact_phase==0 && bracelet(18,markings(points(18,6340)))==7 &&
            EndpointDP(rows(points(18,6340))).height==65537,
            "chronological lower-board check");
    std::cout<<"rise n=17 d=219 8->6 lost=8192 gained=24578; both symbolic port formulas agree"<<std::endl;
    std::cout<<"strict n=18 d=4737 old 9->16 lost=32767 gained=1 98303->65537; "
             <<"lower isomorphic phase=6340, exact edited chronological phases=0"<<std::endl;
}

int main(int argc,char** argv) {
    if (argc>1 && std::string(argv[1])=="filtered") {
        require(argc==4,"usage: window_check filtered first last");
        filtered(std::atoi(argv[2]),std::atoi(argv[3]));return 0;
    }
    if (argc>1 && std::string(argv[1])=="strict") {strict_witness();return 0;}
    if (argc>1 && std::string(argv[1])=="sparse") {
        require(argc==5,"usage: window_check sparse first last max_outside");
        sparse(std::atoi(argv[2]),std::atoi(argv[3]),std::atoi(argv[4]));return 0;
    }
    int first=argc>1?std::atoi(argv[1]):7, last=argc>2?std::atoi(argv[2]):17;
    require(7<=first && first<=last && last<=17,"usage: window_check [first last], 7..17");
    for (int n=first;n<=last;++n) {
        std::map<int,int> shapes;
        std::vector<int> canonical(1<<n,-1);
        for (int w=0;w<(1<<n);++w) if (__builtin_popcount(w)%2)
            canonical[w]=bracelet(n,w);
        int all=0;
        for (int w=0;w<(1<<n);++w) all+=canonical[w]==w;
        for (int u=1;u<=q/2;++u) {
            int w=markings(points(n,u));
            require(canonical[w]>=0,"even marking set");
            shapes.emplace(canonical[w],u);
        }
        std::array<int,2> exact{},drops{},neutral{},older{};
        Count lo=INT64_MAX,hi=0,min_new=INT64_MAX,max_new=0;
        for (auto [shape,u]:shapes) {
            auto out=rows(points(n,u));
            EndpointDP dp(out);
            const auto use=dp.contacts();
            lo=std::min(lo,dp.height);
            hi=std::max(hi,dp.height);
            Count sum=0;
            for(int ti=0;ti<2;++ti) older[ti]+=dp.height==targets[ti];
            for(int i=0;i<n;++i) for(int j=0;j<n;++j) if (out[i]>>j&1) {
                Count lost=use[i*n+j], gained=use[j*n+i];
                Count h=dp.height+gained-lost;
                min_new=std::min(min_new,h);
                max_new=std::max(max_new,h);
                sum+=lost;
                for(int ti=0;ti<2;++ti) if(h==targets[ti]) {
                    ++exact[ti];
                    drops[ti]+=h<dp.height;
                    neutral[ti]+=h==dp.height;
                    if (exact[ti]<=6 || (h<dp.height && drops[ti]<=3)) {
                        std::cout<<"hit n="<<n<<" shape="<<shape<<" d="<<u<<" arc="<<i<<"->"<<j
                                 <<" from="<<dp.height<<" to="<<h<<" lost="<<lost<<" gained="<<gained<<'\n';
                    }
                    auto edited=out;
                    edited[i]^=1u<<j; edited[j]^=1u<<i;
                    require(EndpointDP(edited).height==h,"independent recomputation failed");
                }
            }
            require(sum==(n-1)*dp.height,"path/arc incidence identity");
        }
        std::cout<<"n="<<n<<" shapes="<<shapes.size()<<"/"<<all<<" pairs="<<shapes.size()*n*(n-1)/2
                 <<" baseline="<<lo<<".."<<hi<<" edited="<<min_new<<".."<<max_new;
        for(int t=0;t<2;++t) std::cout<<" target="<<targets[t]<<" hit/drop/neutral/baseline="
            <<exact[t]<<"/"<<drops[t]<<"/"<<neutral[t]<<"/"<<older[t];
        std::cout<<std::endl;
    }
    return 0;
}
