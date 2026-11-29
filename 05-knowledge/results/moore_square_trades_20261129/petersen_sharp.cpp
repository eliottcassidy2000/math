// Exact height spectrum on Petersen's sharp wedge completions.
// Compile with c++ -std=c++17 -O3. Pass --spectrum to print every height.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using Pair = std::pair<int,int>;
using Rows = std::array<int,10>;
using Mask = unsigned long long;
using HeightMap = std::map<int,long long>;

struct Orientation {
    Mask required = 0, ones = 0;
    bool balanced = false;
};

struct Petersen {
    std::vector<int> grounds;
    std::vector<Pair> edges;
    std::array<std::array<int,10>,10> pair_bit{}, edge_bit{};
    std::array<Orientation,1<<15> closing{};
    std::vector<std::array<int,10>> actions;
    Mask edge_positions = 0;

    Petersen(){
        for(int a=0;a<5;++a) for(int b=a+1;b<5;++b) grounds.push_back((1<<a)|(1<<b));
        int next=0;
        for(int i=0;i<10;++i) for(int j=i+1;j<10;++j){
            pair_bit[i][j]=pair_bit[j][i]=next++;
            if(!(grounds[i]&grounds[j])){
                edge_bit[i][j]=edge_bit[j][i]=edges.size();
                edge_positions |= Mask(1)<<pair_bit[i][j];
                edges.emplace_back(i,j);
            }
        }
        std::array<int,5> pi{0,1,2,3,4};
        do {
            std::array<int,10> action{};
            for(int i=0;i<10;++i){
                int g=0;
                for(int j=0;j<5;++j) if((grounds[i]>>j)&1) g|=1<<pi[j];
                action[i]=std::find(grounds.begin(),grounds.end(),g)-grounds.begin();
            }
            actions.push_back(action);
        } while(std::next_permutation(pi.begin(),pi.end()));
        for(int o=0;o<(1<<15);++o){
            Rows out{},in{};
            for(int e=0;e<15;++e){
                auto [u,v]=edges[e];
                if(!(o&(1<<e))) std::swap(u,v);
                out[u]|=1<<v;
                in[v]|=1<<u;
            }
            auto &c=closing[o];
            c.balanced=std::all_of(out.begin(),out.end(),[](int row){
                return __builtin_popcount(row)==1 || __builtin_popcount(row)==2;
            });
            if(!c.balanced) continue;
            for(int v=0;v<10;++v)
                for(int i=0;i<10;++i) if(in[v]&(1<<i))
                    for(int j=0;j<10;++j) if(out[v]&(1<<j)){
                        Mask bit=Mask(1)<<pair_bit[i][j];
                        assert(!(c.required & bit) && !(edge_positions & bit));
                        c.required |= bit;
                        if(j<i) c.ones |= bit;
                    }
            assert(__builtin_popcountll(c.required)==20);
        }
    }

    std::set<int> orbit(int o) const {
        std::set<int> result;
        for(const auto &action:actions){
            int image=0;
            for(int e=0;e<15;++e){
                auto [u,v]=edges[e];
                if(!(o&(1<<e))) std::swap(u,v);
                int a=action[u],b=action[v];
                if(a<b) image|=1<<edge_bit[a][b];
            }
            result.insert(image);
            result.insert(image^((1<<15)-1));
        }
        return result;
    }

    Rows rows(int o, Mask complement) const {
        Rows out{};
        for(int i=0;i<10;++i) for(int j=i+1;j<10;++j){
            bool forward=!(grounds[i]&grounds[j]) ? ((o>>edge_bit[i][j])&1)
                                                 : ((complement>>pair_bit[i][j])&1);
            if(forward) out[i]|=1<<j;
            else out[j]|=1<<i;
        }
        return out;
    }
};

int paths(const Rows &out){
    int ways[1<<10][10]={};
    for(int i=0;i<10;++i) ways[1<<i][i]=1;
    for(int s=1;s<1024;++s)
        for(int ends=s;ends;ends&=ends-1){
            int v=__builtin_ctz(ends), count=ways[s][v];
            if(!count) continue;
            for(int next=out[v]&~s;next;next&=next-1){
                int bit=next&-next;
                ways[s|bit][__builtin_ctz(bit)]+=count;
            }
        }
    int total=0;
    for(int count:ways[1023]) total+=count;
    return total;
}

using Profile = std::array<int,11>;

// Select occupied gaps in an exterior word after deleting the cloned site.
// Within an occupied gap, a transitive block has only its increasing order.
Profile gap_profile(const Rows &out,int site){
    std::array<int,9> word{};
    int n=0;
    for(int i=0;i<10;++i) if(i!=site) word[n++]=i;
    int choose[11][11]={};
    choose[0][0]=1;
    for(int i=1;i<=10;++i){
        choose[i][0]=1;
        for(int j=1;j<=i;++j) choose[i][j]=choose[i-1][j-1]+choose[i-1][j];
    }
    Profile total{};
    do {
        int forced=0, optional=(out[site]>>word.front())&1;
        optional+=(out[word.back()]>>site)&1;
        bool valid=true;
        for(int i=1;i<9;++i){
            int u=word[i-1],v=word[i];
            bool empty=out[u]&(1<<v);
            bool occupy=(out[u]&(1<<site)) && (out[site]&(1<<v));
            if(!empty && !occupy){valid=false;break;}
            forced+=!empty;
            optional+=empty && occupy;
        }
        if(valid) for(int j=0;j<=optional;++j) total[forced+j]+=choose[optional][j];
    } while(std::next_permutation(word.begin(),word.end()));
    return total;
}

// Count oriented odd cycles by their supported vertex subsets.
void extend_cycles(const Rows &out,int first,int last,int used,std::array<int,1024>&cycles){
    int length=__builtin_popcount(used);
    if(length>=3 && length%2 && (out[last]&(1<<first))) ++cycles[used];
    int choices=out[last]&~used&~((1<<(first+1))-1);
    for(;choices;choices&=choices-1){
        int next=choices&-choices;
        extend_cycles(out,first,__builtin_ctz(next),used|next,cycles);
    }
}

std::array<int,4> odd_cycle_packs(const Rows &out){
    std::array<int,1024> cycles{};
    for(int v=0;v<10;++v) extend_cycles(out,v,v,1<<v,cycles);
    std::array<int,4> counts{1,0,0,0};
    for(int s=0;s<1024;++s) if(cycles[s]){
        counts[1]+=cycles[s];
        for(int t=s+1;t<1024;++t) if(!(s&t) && cycles[t]){
            int product=cycles[s]*cycles[t];
            counts[2]+=product;
            int free=1023^(s|t);
            for(int u=free;u>t;u=(u-1)&free) counts[3]+=product*cycles[u];
        }
    }
    return counts;
}

// Write the inflating difference in the power basis 1^k,...,m^k.
// If its leading term dominates at 20, it dominates for every k >= 20.
void check_all_widths(const std::map<Profile,int> &profiles){
    int choose[11][11]={};
    choose[0][0]=1;
    for(int j=1;j<=10;++j){
        choose[j][0]=1;
        for(int i=1;i<=j;++i) choose[j][i]=choose[j-1][i-1]+choose[j-1][i];
    }
    long long solutions=0;
    for(const auto &[delta,weight]:profiles){
        for(int target:{-2,2}){
            Profile coef{};
            for(int j=1;j<=10;++j) for(int i=1;i<=j;++i)
                coef[i]+=delta[j]*choose[j][i]*((j-i)%2?-1:1);
            coef[1]-=target;
            int degree=10;
            while(degree>0 && !coef[degree]) --degree;
            int norm=0;
            for(int c:coef) norm+=std::abs(c);
            // These two bounds keep every subsequent value inside int64.
            assert(degree>=2 && degree<=5 && norm<=10000);
            std::array<long long,11> powers;
            powers.fill(1);
            for(int k=1;k<=20;++k){
                long long value=0;
                for(int i=1;i<=degree;++i){
                    powers[i]*=i;
                    value+=powers[i]*coef[i];
                }
                if(!value){
                    assert(k==1 && target==2);
                    solutions+=weight;
                }
            }
            assert(powers[degree]*std::abs(coef[degree]) >
                   powers[degree-1]*(norm-std::abs(coef[degree])));
        }
    }
    assert(solutions==28800);
    std::cout<<"distinct marked difference profiles "<<profiles.size()
             <<", all widths >=2 have absolute change different from 2\n";
}

int main(int argc,char**argv){
    const Petersen g;
    std::set<int> seen, lower_heights;
    std::map<int,int> orbit_sizes;
    HeightMap heights, changes;
    long long unit_moves=0, sharp_moves=0, vertices=0;
    std::map<Profile,int> lift_profiles;
    bool found=false;
    int best=0, best_e=0;
    Rows best_rows{};
    for(int o=0;o<(1<<15);++o){
        if(!g.closing[o].balanced || seen.count(o)) continue;
        auto images=g.orbit(o);
        seen.insert(images.begin(),images.end());
        ++orbit_sizes[images.size()];
        const auto base=g.closing[o];
        Mask free=((Mask(1)<<45)-1) & ~(base.required|g.edge_positions);
        for(Mask bits=free;;bits=(bits-1)&free){
            Mask complement=base.ones|bits;
            Rows out=g.rows(o,complement);
            int h=paths(out);
            heights[h]+=images.size();
            vertices+=images.size();
            for(int e=0;e<15;++e){
                const auto neighbor=g.closing[o^(1<<e)];
                if(!neighbor.balanced || (complement & neighbor.required)!=neighbor.ones) continue;
                auto [a,b]=g.edges[e];
                out[a]^=1<<b;
                out[b]^=1<<a;
                int other=paths(out);
                out[a]^=1<<b;
                out[b]^=1<<a;
                sharp_moves+=images.size();
                changes[std::abs(other-h)]+=images.size();
                if(other==h+2){
                    unit_moves+=images.size();
                    lower_heights.insert(h);
                    Rows after=out;
                    after[a]^=1<<b;after[b]^=1<<a;
                    for(int site=0;site<10;++site) if(site!=a && site!=b){
                        auto p=gap_profile(out,site), q=gap_profile(after,site);
                        assert(q[1]-p[1]==2);
                        Profile delta{};
                        for(int j=1;j<=10;++j) delta[j]=q[j]-p[j];
                        lift_profiles[delta]+=images.size();
                    }
                    if(!found || h<best){
                        best=h;best_e=e;best_rows=out;found=true;
                    }
                }
            }
            if(!bits) break;
        }
    }
    assert(seen.size()==1968 && vertices==1968*1024);
    assert(sharp_moves%2==0 && changes[2]==2*unit_moves);
    std::cout<<"balanced "<<seen.size()<<" orbit sizes (size:multiplicity)";
    for(auto [size,mult]:orbit_sizes) std::cout<<" "<<size<<":"<<mult;
    std::cout<<"\ncompletions "<<vertices<<" heights "<<heights.size()
             <<" min "<<heights.begin()->first<<" max "<<heights.rbegin()->first
             <<" realized min/max multiplicities "<<heights.begin()->second<<" "<<heights.rbegin()->second
             <<"\nsharp undirected graph-edge moves "<<sharp_moves/2
             <<" equal-height "<<changes[0]/2<<" unit "<<unit_moves
             <<" distinct lower heights "<<lower_heights.size()<<"\n";
    if(found){
        auto [a,b]=g.edges[best_e];
        std::cout<<"first unit "<<best<<" -> "<<best+2<<" edge "<<a<<" "<<b<<" rows";
        for(int row:best_rows) std::cout<<" "<<row;
        std::cout<<"\nlast unit "<<*lower_heights.rbegin()<<" -> "<<*lower_heights.rbegin()+2<<"\n";
        Rows after=best_rows;
        after[a]^=1<<b;after[b]^=1<<a;
        for(const auto &rows:{best_rows,after}){
            auto packs=odd_cycle_packs(rows);
            assert(paths(rows)==1+2*packs[1]+4*packs[2]+8*packs[3]);
            std::cout<<"odd-cycle packs "<<packs[1]<<" "<<packs[2]<<" "<<packs[3]<<"\n";
        }
    }
    check_all_widths(lift_profiles);
    if(argc==2 && std::string(argv[1])=="--spectrum"){
        for(auto [h,mult]:heights) std::cout<<h<<" "<<mult<<" "<<lower_heights.count(h)<<"\n";
    }
    if(argc==2 && std::string(argv[1])=="--profiles"){
        for(const auto &[p,mult]:lift_profiles){
            std::cout<<"profile "<<mult;
            for(int i=1;i<=10;++i) std::cout<<" "<<p[i];
            std::cout<<"\n";
        }
    }
}
