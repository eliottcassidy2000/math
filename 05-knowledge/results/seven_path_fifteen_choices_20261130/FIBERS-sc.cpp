// Find self-converse tournaments with exactly 55 path presentations through 14.
// Each anti-involution pair is labelled i, i+5 with i beating i+5.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>

using Rows = std::array<unsigned, 16>;

static int pop(unsigned x) { return __builtin_popcount(x); }

static int automorphisms(const Rows& row, int n, const std::array<int,16>& order,
                         const Rows& same, int k, std::array<int,16>& perm, unsigned used) {
    if (k == n) return 1;
    int v = order[k], total = 0;
    unsigned choices = same[v] & ~used;
    for (; choices; choices &= choices - 1) {
        int j = __builtin_ctz(choices);
        bool ok = true;
        for (int i = 0; i < k && ok; ++i) {
            int w = order[i];
            ok = ((row[v] >> w) & 1) == ((row[j] >> perm[w]) & 1);
        }
        if (ok) {
            perm[v] = j;
            total += automorphisms(row,n,order,same,k+1,perm,used | (1u << j));
        }
    }
    return total;
}

static int strong(const Rows& row, int n) {
    // A directed cut with a source side of size k is detected by Landau equality
    // on the smallest k outdegrees (the sink side).
    std::array<int,16> scores{};
    for (int j=0; j<n; ++j) scores[j] = pop(row[j]);
    std::sort(scores.begin(),scores.begin()+n);
    int sum = 0;
    for (int k=1; k<n; ++k) {
        sum += scores[k-1];
        if (2*sum == k*(k-1)) return 0;
    }
    return 1;
}

static int paths(const Rows& row, int n) {
    const int full = (1 << n) - 1;
    std::vector<std::array<int,16>> dp(full+1);
    for (int v=0;v<n;++v) dp[1<<v][v]=1;
    for (int s=1;s<=full;++s) {
        for (unsigned ends=s;ends;ends &= ends-1) {
            int v=__builtin_ctz(ends), total=dp[s][v];
            if (!total) continue;
            for (unsigned opts=row[v] & ~s; opts;opts &= opts-1) {
                int w=__builtin_ctz(opts);
                dp[s|(1<<w)][w]+=total;
            }
        }
    }
    return std::accumulate(dp[full].begin(),dp[full].begin()+n,0);
}

static int automorphism_order(const Rows& row, int n) {
    std::array<unsigned long long,16> colors{};
    for (int v=0;v<n;++v) {
        colors[v] = static_cast<unsigned long long>(pop(row[v])) << 56;
        for (unsigned opt=row[v]; opt; opt &= opt-1)
            colors[v] += 1ULL << (4 * pop(row[__builtin_ctz(opt)]));
    }
    Rows same{};
    std::array<int,16> order{},perm{};
    bool rigid=true;
    for (int v=0;v<n;++v) {
        for (int w=0;w<n;++w) if (colors[v]==colors[w]) same[v]|=1u<<w;
        if(pop(same[v])>1) rigid=false;
        order[v]=v;
    }
    if(rigid) return 1;
    std::stable_sort(order.begin(),order.begin()+n,[&](int v,int w){return pop(same[v])<pop(same[w]);});
    return automorphisms(row,n,order,same,0,perm,0);
}

static void census(int n) {
    int cards=0, nonrigid=0, candidates=0, hits=0;
    const int pairs=n/2, center=n-1;
    std::vector<std::pair<int,int>> cross;
    for (int i=0;i<pairs;++i)
        for (int j=i+1;j<pairs;++j) {
            cross.emplace_back(i,j);
            cross.emplace_back(i,j+pairs);
        }
    for (int root_wins=0;root_wins<=(n%2 ? pairs : 0);++root_wins) {
        Rows row{};
        auto arrow=[&](int a,int b){row[a]|=1u<<b;};
        auto mate=[&](int v){return v<pairs ? v+pairs : v-pairs;};
        for (int i=0;i<pairs;++i) {
            arrow(i,i+pairs);
            if (n%2) {
                if (i<root_wins) {arrow(center,i);arrow(i+pairs,center);}
                else {arrow(i,center);arrow(center,i+pairs);}
            }
        }
        for (auto [a,b]:cross) {arrow(a,b);arrow(mate(b),mate(a));}
        int limit=1<<cross.size();
        for (int t=0;t<limit;++t) {
            if (t) {
                auto [a,b]=cross[__builtin_ctz(t)];
                row[a]^=1u<<b;row[b]^=1u<<a;
                int c=mate(a),d=mate(b);
                row[c]^=1u<<d;row[d]^=1u<<c;
            }
            // Relabel pairs within each fixed root-contact block by nondecreasing score.
            bool sorted = true;
            for (int v=1;v<pairs;++v)
                if (v!=root_wins && pop(row[v-1])>pop(row[v])) {sorted=false;break;}
            if (!sorted || !strong(row,n)) continue;
            ++cards;
            int aut=automorphism_order(row,n);
            if (aut==1) continue;
            ++nonrigid;
            // The exact Busch floors are 125 at 10 and 225 at 11.
            if (55*aut < (n==10 ? 125 : 225)) continue;
            ++candidates;
            int h=paths(row,n);
            if(h!=55*aut) continue;
            ++hits;
            if(hits<6) {
                std::cout<<"n="<<n<<" paths="<<h<<" order="<<aut<<" rows=";
                for(int j=0;j<n;++j) std::cout<<row[j]<<',';
                std::cout<<'\n';
            }
        }
    }
    std::cout<<"n="<<n<<" ordered strong charts="<<cards<<" nonrigid="<<nonrigid
             <<" floor candidates="<<candidates<<" hits="<<hits<<'\n';
}
// Enumerate a normalized prime-order rotation and a reversing involution.
// Orientations of two-element orbits of tau on the fixed vertices can be fixed
// by swapping their two labels. Tied score groups still permit duplicates.
static void prime_census(int n, int p, int r, int epsilon, int floor) {
    int fixed=n-r*p;
    auto rotate=[&](int i){return i>=r*p ? i : p*(i/p)+(i%p+1)%p;};
    auto reflect=[&](int i){
        if(i>=r*p) {
            int j=i-r*p;
            return r*p+((fixed%2 && j==fixed-1) ? j : (j^1));
        }
        int j=i/p, k=i%p;
        int jj=(r%2 && j==r-1) ? j : (j^1);
        return p*jj + (p+epsilon*k)%p;
    };
    std::array<std::array<bool,16>,16> seen{};
    Rows row{};
    std::vector<std::vector<std::pair<int,int>>> flips;
    for (int i=0;i<n;++i) for (int j=i+1;j<n;++j) if (!seen[i][j]) {
        std::vector<std::pair<int,int>> orbit{{i,j}};
        seen[i][j]=seen[j][i]=true;
        row[i] |= 1u<<j;
        for (size_t k=0;k<orbit.size();++k) {
            auto [a,b]=orbit[k];
            for (auto [u,v]: {std::pair{rotate(a),rotate(b)},std::pair{reflect(b),reflect(a)}}) {
                if (!seen[u][v]) {
                    seen[u][v]=seen[v][u]=true;
                    row[u] |= 1u<<v;
                    orbit.emplace_back(u,v);
                } else {
                    assert(row[u] & (1u<<v));
                }
            }
        }
        if (!(i>=r*p && reflect(i)==j)) flips.push_back(orbit);
    }
    int hits=0, strong_charts=0, tested=0;
    assert(flips.size()<32);
    const unsigned limit=1u<<flips.size();
    for (unsigned t=0;t<limit;++t) {
        if (t) for (auto [a,b]:flips[__builtin_ctz(t)]) {
            row[a]^=1u<<b;
            row[b]^=1u<<a;
        }
        bool sorted=true;
        for (int j=r*p+2;j<r*p+2*(fixed/2);j+=2)
            if (pop(row[j-2])>pop(row[j])) {sorted=false; break;}
        if (!sorted || !strong(row,n)) continue;
        ++strong_charts;
        int aut=automorphism_order(row,n);
        if (55*aut<floor) continue;
        ++tested;
        if (paths(row,n)==55*aut) {
            ++hits;
            if (hits==1) {
                std::cout<<"witness:";
                for(int j=0;j<n;++j) std::cout<<' '<<row[j];
                std::cout<<'\n';
            }
        }
    }
    std::cout<<"n="<<n<<" p="<<p<<" cycles="<<r<<" sign="<<epsilon
             <<" bits="<<flips.size()<<" strong charts="<<strong_charts
             <<" floor candidates="<<tested<<" hits="<<hits<<std::endl;
}

int main(int argc, char** argv) {
    int first = argc>1 ? std::atoi(argv[1]) : 10;
    int last = argc>1 ? first : 14;
    for (int n=first; n<=last; ++n) {
        if (n==10 || n==11) {census(n); continue;}
        if (n<12 || n>14) return 1;
        int floor = n==12 ? 375 : n==13 ? 625 : 1125;
        for(int p:{3,5,7,11,13}) for(int r=1;r*p<=n;++r) {
            if (r%2+(n-r*p)%2>1) continue;
            for (int sign:{1,-1})
                if (!(r%2 && sign==1)) prime_census(n,p,r,sign,floor);
        }
    }
}
