// The run decomposition works modulo 2^32 even when an ordinary subset table
// on the large deletion would require several gigabytes.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>
namespace previous {
#include "boundary_check.cpp"
}
using previous::Board;
using previous::Flags;
using previous::LowCircular;
using previous::Mask;
using Residue=std::uint32_t;

struct ModuleApex {
    int n;
    std::vector<Residue> end,start,between;

    explicit ModuleApex(const Board& out):n(out.size()),end(n),start(n),between(n*n) {
        std::vector<int> group(n),rank(n),parent(n);
        std::iota(parent.begin(),parent.end(),0);
        auto root=[&](int a) { while (parent[a]!=a) a=parent[a]; return a; };
        for (int x=0; x<n; ++x) for (int y=0; y<x; ++y) {
            auto outside=previous::full_mask(n) ^ ((1u<<x)|(1u<<y));
            if (!((out[x]^out[y]) & outside)) parent[root(x)]=root(y);
        }
        std::vector<int> reps,sizes,step;
        int states=1;
        for (int x=0; x<n; ++x) if (root(x)==x) {
            Mask mask=0;
            for (int y=0; y<n; ++y) if (root(y)==x) {
                mask|=1u<<y;
                group[y]=reps.size();
            }
            for (int y=0; y<n; ++y) if ((mask>>y)&1u)
                rank[y]=previous::size_of((~out[y])&mask)-1;
            int len=previous::size_of(mask);
            reps.push_back(x); sizes.push_back(len); step.push_back(states);
            states*=len+1;
        }
        int k=sizes.size();
        std::vector<int> digit(states*k);
        std::vector<Residue> left(states*k),right(states*k),e(k),b(k);
        for (int i=0; i<k; ++i) left[i]=right[i]=1;
        for (int s=1; s<states; ++s) {
            for (int i=0; i<k; ++i) {
                int count=s/step[i]%(sizes[i]+1);
                digit[s*k+i]=count;
                e[i]=b[i]=0;
                for (int l=1; l<=count; ++l) {
                    int prev=(s-l*step[i])*k+i;
                    e[i]+=previous::binomial[count][l]*left[prev];
                    b[i]+=previous::binomial[count][l]*right[prev];
                }
            }
            for (int i=0; i<k; ++i) for (int j=0; j<k; ++j) if (i!=j) {
                if ((out[reps[j]]>>reps[i])&1u) left[s*k+i]+=e[j];
                else right[s*k+i]+=b[j];
            }
        }
        auto choose=[](int m,int l)->Residue {
            return (l<0 || l>m) ? 0 : previous::binomial[m][l];
        };
        for (int x=0; x<n; ++x) {
            int a=group[x];
            for (int l=1; l<=sizes[a]; ++l) {
                int at=(states-1-l*step[a])*k+a;
                end[x]+=choose(rank[x],l-1)*left[at];
                start[x]+=choose(sizes[a]-1-rank[x],l-1)*right[at];
            }
        }
        for (int a=0; a<k; ++a) for (int b=0; b<k; ++b) {
            for (int l=1; l<=sizes[a]; ++l)
                for (int r=1; r<=sizes[b]-(a==b ? l : 0); ++r) {
                    int budget=states-1-l*step[a]-r*step[b];
                    Residue kernel=0;
                    for (int s=0; s<=budget; ++s) {
                        Residue ways=1;
                        for (int i=0; i<k && ways; ++i)
                            ways*=choose(digit[budget*k+i],digit[s*k+i]);
                        if (ways) kernel+=ways*left[s*k+a]*right[(budget-s)*k+b];
                    }
                    for (int x=0; x<n; ++x) if (group[x]==a)
                        for (int y=0; y<n; ++y) if (group[y]==b && x!=y) {
                            int i=rank[x],j=rank[y];
                            Residue runs=0;
                            if (a!=b || i<j) {
                                runs=choose(i,l-1)*choose(sizes[b]-1-j,r-1);
                            } else {
                                // The two distinguished runs may compete for
                                // interior sites strictly between y and x.
                                for (int t=0; t<l; ++t)
                                    runs+=choose(i-j-1,t)*choose(j,l-1-t)*choose(sizes[a]-j-2-t,r-1);
                            }
                            between[x*n+y]+=kernel*runs;
                        }
                }
        }
    }

    Residue height(Mask q) const {
        Residue total=0;
        for (int i=0; i<n; ++i) if ((q>>i)&1u) {
            total+=start[i];
        } else {
            total+=end[i];
            for (Mask b=q; b; b&=b-1) total+=between[i*n+previous::lowest(b)];
        }
        return total;
    }
};

void incident(int d, const LowCircular& low, unsigned goal, std::array<long,3>& hits) {
    for (Mask w:low.representative) {
        Board board=previous::circular_board(d,w);
        ModuleApex apex(board);
        for (Mask q:previous::circular_extensions(board)) {
            Residue h=apex.height(q);
            hits[0]+=h==goal;
            std::vector<Residue> one(d);
            for (int i=0; i<d; ++i) {
                one[i]=apex.height(q^(1u<<i));
                hits[1]+=one[i]==goal;
            }
            for (int i=0; i<d; ++i) for (int j=0; j<i; ++j) {
                Residue cross=apex.between[i*d+j]+apex.between[j*d+i];
                if (((q>>i)^(q>>j))&1u) cross=0u-cross;
                hits[2]+=(one[i]+one[j]-h-cross)==goal;
            }
        }
    }
}

previous::Marked one_table(int d, const LowCircular& low, unsigned goal) {
    previous::Marked good;
    for (Mask w:low.representative) {
        ModuleApex apex(previous::circular_board(d,w));
        Mask signs=previous::signs_of(d,w), full=previous::full_mask(d);
        for (int b=0; b<d; ++b) for (int lift=0; lift<2; ++lift) {
            Mask before=previous::full_mask(b);
            Mask q=(full^before)^signs^(lift ? full : 0);
            Mask new_signs=(signs&before)|((signs&~before)<<1)|(Mask(lift)<<b);
            Mask extension=previous::word_of(d+1,new_signs);
            for (int i=0; i<d; ++i)
                if (apex.height(q^(1u<<i))<=goal)
                    previous::register_edge(good,d+1,extension,b,i+(i>=b));
        }
    }
    return good;
}

void disjoint(int n, const LowCircular& low, unsigned goal) {
    auto good=one_table(n-2,low,goal);
    Flags seen(1u<<n);
    long leaves=0,hits=0;
    for (Mask w=1; w<seen.size(); ++w) {
        if (!(previous::size_of(w)&1) || seen[w]) continue;
        previous::mark_orbit(n,w,seen,1);
        std::vector<Mask> dropped(n),allowed(n),strong(n);
        for (int i=0; i<n; ++i) {
            dropped[i]=previous::erase_site(n,w,i);
            for (int j=i+1; j<n; ++j) {
                int t=low.flag[previous::erase_site(n-1,dropped[i],j-1)];
                if (t) { allowed[i]|=1u<<j; allowed[j]|=1u<<i; }
                if (t==2) { strong[i]|=1u<<j; strong[j]|=1u<<i; }
            }
        }
        auto passes=[&](int rem,int p,int q) {
            return good.count(previous::pair_key(dropped[rem],p-(p>rem),q-(q>rem)));
        };
        auto board=previous::circular_board(n,w);
        for (int a=0; a<n; ++a) for (int b=a+1; b<n; ++b) {
            Mask other=allowed[a]&allowed[b]&~previous::full_mask(a+1);
            for (Mask x=other; x; x&=x-1) for (Mask y=x&(x-1); y; y&=y-1) {
                int i=previous::lowest(x),j=previous::lowest(y);
                if (!((strong[a]|strong[b])&((1u<<i)|(1u<<j)))) continue;
                if (!passes(a,i,j)||!passes(b,i,j)||!passes(i,a,b)||!passes(j,a,b)) continue;
                ++leaves;
                auto edited=board;
                previous::flip(edited,a,b); previous::flip(edited,i,j);
                if (previous::capped_height(edited,goal+1)==goal) {
                    ++hits;
                    std::cout<<"hit "<<n<<" "<<w<<" "<<a<<" "<<b<<" "<<i<<" "<<j<<'\n';
                }
            }
        }
    }
    std::cout<<"disjoint order "<<n<<" evaluated "<<leaves<<" hits "<<hits<<std::endl;
}

void controls() {
    for (int n=2; n<=8; ++n) for (Mask w=1; w<(1u<<n); ++w) if (previous::size_of(w)&1) {
        auto a=previous::circular_board(n,w);
        auto compare=[&]() {
            previous::Apex literal(a);
            ModuleApex compressed(a);
            for (int i=0; i<n; ++i) {
                previous::check(literal.start[i]==compressed.start[i] &&
                                literal.end[i]==compressed.end[i],"endpoint coefficient");
                for (int j=0; j<n; ++j)
                    previous::check(literal.between[i][j]==compressed.between[i*n+j],
                                    "two-run coefficient");
            }
        };
        compare();
        previous::flip(a,0,n-1);
        compare();
    }
    auto b=previous::shadow(13,278);
    std::vector<unsigned> h{previous::literal_height(b)};
    for (auto [i,j]:std::vector<std::pair<int,int>>{{8,10},{3,2},{3,12}}) {
        previous::flip(b,i,j);
        h.push_back(previous::literal_height(b));
    }
    previous::check(h==std::vector<unsigned>{1535635,1108687,1038971,917511},"k=17 witness");
    b=previous::shadow(13,201);
    previous::check(previous::literal_height(b)==1879211,"k=18 parent");
    auto other=b;
    previous::flip(b,0,12); previous::flip(other,4,9);
    previous::check(previous::literal_height(b)==1648797 &&
                    previous::literal_height(other)==2089057,"k=18 intermediate heights");
    previous::flip(b,4,9);
    previous::check(previous::literal_height(b)==1835015,"k=18 landing");
    std::cout<<"Full coefficient controls and two literal witnesses passed\n";
}

int main(int argc,char** argv) {
    for (int i=0; i<26; ++i) {
        previous::binomial[i][0]=previous::binomial[i][i]=1;
        for (int j=1; j<i; ++j)
            previous::binomial[i][j]=previous::binomial[i-1][j]+previous::binomial[i-1][j-1];
    }
    if (argc==2 && std::string(argv[1])=="--controls") { controls(); return 0; }
    if (argc<3) return 2;
    int k=std::stoi(argv[1]);
    if (k!=17 && k!=18) return 2;
    unsigned goal=7*((1u<<k)+1);
    bool node=std::string(argv[2])=="incident";
    if (!node && std::string(argv[2])!="disjoint") return 2;
    int first=argc>3 ? std::stoi(argv[3]) : 14;
    int last=argc>4 ? std::stoi(argv[4]) : k+6;
    if (!node && (first<4 || last>k+6 || first>last)) return 2;
    int max_body=node ? k+4 : last-2;
    LowCircular low{Flags{0,1},{1}};
    long cases=0;
    std::array<long,3> hits{};
    for (int d=2; d<=max_body; ++d) {
        low=previous::next_level(d,low.flag,goal+1);
        if (node) {
            incident(d,low,goal,hits);
            cases+=low.representative.size();
        } else if (d+2>=first) disjoint(d+2,low,goal);
    }
    if (node)
        std::cout<<"incident k "<<k<<" bodies "<<cases<<" residue hits "
                 <<hits[0]<<" "<<hits[1]<<" "<<hits[2]<<'\n';
}
