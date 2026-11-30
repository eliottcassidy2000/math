// Split the exterior order after its sixth vertex. The two induced six-site
// return matrices determine exact local tables, with free internal orientations.
#include <algorithm>
#include <array>
#include <bit>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using Scalar = long long;
using Profile = std::array<int,8>;
using Polynomial = std::array<int,5>;
using HalfPaths = std::array<std::array<Polynomial,6>,2>; // prefix/suffix, endpoint
using Aggregate = std::array<std::array<Polynomial,2>,2>; // all ends, seam-eligible ends
using Signed = std::array<Scalar,2>; // upper bounds on positive and negative parts
using Shifted = std::array<std::array<std::array<Signed,5>,2>,2>;
using Limits = std::array<Signed,8>;
constexpr int shifts[][2] = {{1,1},{1,2},{1,3},{2,3},{3,4},{2,1},{3,2}};
constexpr int phases = sizeof(shifts)/sizeof(*shifts);
constexpr int orbit[] = {1,1,1,2,6,24,120,720};
int choose(int n,int k) {
    return k<0 || k>n ? 0 : (k==0 ? 1 : choose(n-1,k-1)*n/k);
}
Scalar power(int x,int n) {
    Scalar product=1;
    for (int j=0;j<n;++j) product*=x;
    return product;
}

struct LocalTables {
    int type[7][512]{}, count=0;
    std::vector<std::set<Aggregate>> profiles;
    std::vector<std::array<Shifted,phases>> shifted;
    std::vector<Profile> positive;
    std::vector<std::array<Limits,phases>> signed_bounds;

    LocalTables() {
        // Canonical form of a small bicoloured graph: permute the upper rows,
        // then sort the column words. Each side has at most six vertices.
        for (int u=0;u<=6;++u) {
            int l=6-u;
            std::map<int,int> ids;
            for (int mask=0;mask<(1<<(u*l));++mask) {
                std::vector<int> rows(u);
                std::iota(rows.begin(),rows.end(),0);
                int best=512;
                do {
                    std::vector<int> cols(l);
                    for (int j=0;j<l;++j) for (int i=0;i<u;++i)
                        cols[j] |= ((mask>>(rows[i]*l+j))&1)<<i;
                    std::sort(cols.begin(),cols.end());
                    int key=0;
                    for (int c:cols) key=(key<<u)|c;
                    best=std::min(best,key);
                } while(std::next_permutation(rows.begin(),rows.end()));
                if (!ids.count(best)) ids[best]=count++;
                type[u][mask]=ids.at(best);
            }
        }
        profiles.resize(count);
        shifted.resize(count);
    }

    void record(const std::string& word) {
        if (word.size()!=15) throw std::runtime_error("expected order-six tournament");
        int adj[6][6]{}, pos=0;
        for (int i=0;i<6;++i) for (int j=i+1;j<6;++j) {
            if (word[pos]!='1' && word[pos]!='0') throw std::runtime_error("invalid arc");
            adj[i][j]=word[pos++]=='1';
            adj[j][i]=1-adj[i][j];
        }
        std::array<HalfPaths,64> paths{};
        std::array<int,6> order{0,1,2,3,4,5};
        do {
            int defects=0;
            for (int i=0;i<5;++i) defects|=(1-adj[order[i]][order[i+1]])<<i;
            if (defects&(defects<<1)) continue;
            int free_bits=63^(defects|(defects<<1));
            for (int f=free_bits;;f=(f-1)&free_bits) {
                int colors=f|defects, labeling=0;
                for (int i=0;i<6;++i) if (colors&(1<<i)) labeling|=1<<order[i];
                int gaps=std::popcount(unsigned(colors&~(colors>>1)&31));
                int mandatory=std::popcount(unsigned(defects));
                for (int side=0;side<2;++side) {
                    int slots=gaps+(side==0 ? !(colors&1) : colors>>5);
                    int endpoint=order[side==0 ? 5 : 0];
                    for (int k=mandatory;k<=slots;++k)
                        paths[labeling][side][endpoint][k]+=choose(slots-mandatory,k-mandatory);
                }
                if (!f) break;
            }
        } while(std::next_permutation(order.begin(),order.end()));

        for (int colors=0;colors<64;++colors) {
            int mask=0,bit=0;
            for (int i=0;i<6;++i) if (colors&(1<<i))
                for (int j=0;j<6;++j) if (!(colors&(1<<j))) mask|=adj[j][i]<<bit++;
            int id=type[std::popcount(unsigned(colors))][mask];
            Aggregate aggregate{};
            for (int side=0;side<2;++side) for (int x=0;x<6;++x) {
                bool eligible=((colors>>x)&1)!=(side==1);
                for (int k=0;k<=4;++k) {
                    auto v=paths[colors][side][x][k];
                    aggregate[side][0][k]+=v;
                    if (eligible) aggregate[side][1][k]+=v;
                }
            }
            profiles[id].insert(aggregate);
            for (int f=0;f<phases;++f) {
                auto [a,d]=shifts[f];
                Shifted sums{};
                for (int side=0;side<2;++side) for (int x=0;x<6;++x) for (int i=0;i<=4;++i) {
                    Scalar v=0;
                    for (int j=i;j<=4;++j)
                        v+=paths[colors][side][x][j]*choose(j,i)*power(-a,j-i)*power(d,4-j);
                    sums[side][(colors>>x)&1][i][v<0]+=std::abs(v);
                }
                for (int side=0;side<2;++side) for (int c=0;c<2;++c)
                    for (int i=0;i<=4;++i) for (int h=0;h<2;++h) {
                        auto& entry=shifted[id][f][side][c][i][h];
                        entry=std::max(entry,sums[side][c][i][h]);
                    }
            }
        }
    }

    void join() {
        positive.resize(count*count);
        signed_bounds.resize(count*count);
        for (int x=0;x<count;++x) for (int y=0;y<count;++y) {
            int key=x*count+y;
            if (profiles[x].empty() || profiles[y].empty()) throw std::runtime_error("missing local type");
            for (const auto& p:profiles[x]) for (const auto& q:profiles[y]) {
                Profile v{};
                for (int i=0;i<=4;++i) for (int j=0;j<=4 && i+j<8;++j) {
                    v[i+j]+=p[0][0][i]*q[1][0][j];
                    if (i+j+1<8) v[i+j+1]+=p[0][1][i]*q[1][1][j];
                }
                for (int k=0;k<8;++k) positive[key][k]=std::max(positive[key][k],v[k]);
            }
            for (int f=0;f<phases;++f) {
                auto [a,d]=shifts[f];
                auto& bounds=signed_bounds[key][f];
                for (int l=0;l<2;++l) for (int r=0;r<2;++r)
                    for (int i=0;i<=4;++i) for (int j=0;j<=4 && i+j<8;++j)
                        for (int p=0;p<2;++p) for (int q=0;q<2;++q) {
                            Scalar m=shifted[x][f][0][l][i][p]*shifted[y][f][1][r][j][q];
                            int k=i+j, sign=p^q;
                            if (l==1 && r==0) {
                                bounds[k][sign]+=std::max(d-a,0)*m;
                                bounds[k][sign^1]+=a*m;
                                if (k+1<8) bounds[k+1][sign]+=m;
                            } else bounds[k][sign]+=d*m;
                        }
            }
        }
    }
};

struct Target { int width; Profile b{}; };
struct Cut {
    int u, l, u_mask, l_mask, project[128][128]{};
    std::vector<std::array<int,3>> splits;
    explicit Cut(int upper):u(upper),l(12-upper),u_mask((1<<u)-1),l_mask((1<<l)-1) {
        for (int m=0;m<=l_mask;++m) for (int x=0;x<=l_mask;++x) {
            int i=0;
            for (int b=m;b;b&=b-1) project[m][x]|=int(bool(x&(b&-b)))<<i++;
        }
        for (int a=0;a<=u_mask;++a) for (int b=0;b<=l_mask;++b) {
            int s=std::popcount(unsigned(a));
            if (s+std::popcount(unsigned(b))==6) splits.push_back({a,b,s});
        }
    }
    void test(const std::string& graph,const LocalTables& local,const std::vector<Target>& rows) const {
        if (graph.size()!=12 || graph.front()!=75) throw std::runtime_error("expected graph6");
        int x[6]{},e=0,bit=0;
        for (int j=1;j<12;++j) for (int i=0;i<j;++i,++bit)
            if (((graph[1+bit/6]-63)>>(5-bit%6))&1) {
                if (i>=u || j<u) throw std::runtime_error("wrong colour classes");
                x[i]|=1<<(j-u);
                ++e;
            }
        int m5=0,m6=0;
        for (int sub=0;sub<=u_mask;++sub) if (std::popcount(unsigned(sub))==5) {
            int dp[128]{}; dp[0]=1;
            for (int k=0;k<u;++k) if (sub&(1<<k)) {
                for (int m=l_mask;m>=0;--m) if (dp[m]) {
                    int v=dp[m]; dp[m]=0;
                    for (int b=x[k]&~m;b;b&=b-1) dp[m|(b&-b)]+=v;
                }
            }
            for (int m=0;m<=l_mask;++m) {
                m5+=dp[m];
                if (u==6 && sub==31 && (x[5]&~m)) m6+=dp[m];
            }
        }
        std::vector<int> ids;
        int offset=(u==6 ? (48-e)*m6 : 0);
        for (int i=0;i<int(rows.size());++i) {
            const auto& b=rows[i].b;
            if (b[7]==m6 && m5+offset<=b[6] && b[6]<=36*m5+offset) ids.push_back(i);
        }
        if (ids.empty()) return;
        std::array<int,4096> type{};
        for (auto [a,b,s]:splits) {
            int code=0,shift=0;
            for (int z=a;z;z&=z-1) {
                code|=project[b][x[std::countr_zero(unsigned(z))]]<<shift;
                shift+=6-s;
            }
            type[(b<<u)|a]=local.type[s][code];
        }
        std::map<int,int> histogram;
        for (auto [a,b,s]:splits) {
            int m=(b<<u)|a;
            ++histogram[type[m]*local.count+type[4095^m]];
        }
        Profile upper{};
        for (auto [key,n]:histogram) for (int k=1;k<=7;++k) upper[k]+=n*local.positive[key][k];
        std::erase_if(ids,[&](int id) {
            for (int k=1;k<=7;++k) if (orbit[k]*rows[id].b[k]>upper[k]) return true;
            return false;
        });
        if (ids.empty()) return;
        std::array<Limits,phases> caps{};
        for (auto [key,n]:histogram) for (int f=0;f<phases;++f) for (int k=0;k<8;++k)
            for (int sign=0;sign<2;++sign) caps[f][k][sign]+=n*local.signed_bounds[key][f][k][sign];

        for (int id:ids) {
            int flags=0;
            for (int delta:{0,2}) {
                Scalar low=1, high=1039170; // unknown H of the exterior alone
                for (int f=0;f<phases && low<=high;++f) {
                    auto [a,d]=shifts[f];
                    for (int k=0;k<=7;++k) {
                        Scalar v=0;
                        for (int j=std::max(1,k);j<=7;++j)
                            v+=Scalar(rows[id].b[j]+(j==1 ? delta : 0))*orbit[j]*choose(j,k)
                               *power(-a,j-k)*power(d,9-j);
                        if (k) {
                            if (v>caps[f][k][0] || -v>caps[f][k][1]) { low=2; high=1; break; }
                        } else {
                            Scalar step=power(d,9);
                            // Padding by 1 gives conservative outer bounds under integer truncation.
                            low=std::max(low,(-caps[f][0][1]-v)/step-1);
                            high=std::min(high,(caps[f][0][0]-v)/step+1);
                        }
                    }
                }
                if (low<=high) flags|=delta==0 ? 1 : 2;
            }
            if (flags) std::cout<<id<<' '<<graph<<' '<<flags<<'\n';
        }
    }
};
int main(int argc,char** argv) {
    if (argc!=4) return 1;
    int u=std::stoi(argv[1]);
    if (u!=5 && u!=6) return 1;
    LocalTables local;
    std::ifstream classes(argv[2]), targets(argv[3]);
    std::string line;
    int seen=0;
    while (classes>>line) { local.record(line); ++seen; }
    if (seen!=56 || local.count!=94) return 1;
    local.join();
    Target next;
    std::vector<Target> rows;
    while (targets>>next.width) {
        for (int k=1;k<=7;++k) if (!(targets>>next.b[k])) return 1;
        rows.push_back(next);
    }
    Cut cut(u);
    seen=0;
    while (std::cin>>line) { cut.test(line,local,rows); ++seen; }
    return seen==(u==5 ? 136758 : 251610) ? 0 : 1;
}
