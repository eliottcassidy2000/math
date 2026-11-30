// Read default upper-triangle gentourng output; emit distinct two-port profiles.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <string>

using Profile = std::array<long long, 8>;
// Positions (1,1), (2,1), (1,2), (3,1), (1,3), (4,1), (2,2), (1,4).
constexpr int a[] = {1,2,1,3,1,4,2,1};
constexpr int b[] = {1,1,2,1,3,1,2,4};
constexpr int choose[5][5] = {{1},{1,1},{1,2,1},{1,3,3,1},{1,4,6,4,1}};

struct Reader {
    std::array<unsigned, 12> out{};
    int first, second;
    bool exceeds = false;
    long long runs[5][5]{};

    void walk(unsigned unused, int x, int y, unsigned allowed) {
        if (x*y>4 || x>4 || y>4) {
            exceeds = true;
            return;
        }
        if (!unused && x && y) ++runs[x][y];
        unsigned moves = (unused | (1u<<first) | (1u<<second)) & allowed;
        while (moves && !exceeds) {
            int v=__builtin_ctz(moves);
            moves &= moves-1;
            walk(unused & ~(1u<<v), x+(v==first), y+(v==second), out[v]);
        }
    }

    unsigned guards(unsigned all, int v) const {
        unsigned common = all & ~(1u<<v);
        const unsigned in = common & ~out[v];
        for (unsigned remaining=out[v]; remaining && common; remaining &= remaining-1) {
            int a=__builtin_ctz(remaining);
            unsigned crossing = out[a] & in;
            if (!crossing) continue;
            unsigned ends = 1u<<a;
            if (!(crossing & (crossing-1))) ends |= crossing;
            common &= ends;
        }
        return common;
    }

    Profile measure(unsigned all,int f,int s) {
        first=f;
        second=s;
        exceeds=false;
        for (auto& row : runs) std::fill(std::begin(row),std::end(row),0);
        walk(all & ~(1u<<f) & ~(1u<<s),0,0,all);
        Profile h{};
        if (exceeds) return h;
        for (int j=0; j<8; ++j)
            for (int x=a[j]; x<=4; ++x)
                for (int y=b[j]; x*y<=4; ++y) {
                    int sign=(x+y-a[j]-b[j])%2 ? -1 : 1;
                    h[j]+=sign*choose[x][a[j]]*choose[y][b[j]]*runs[x][y];
                }
        return h;
    }
};

int main(int argc,char** argv) {
    if (argc!=2 && argc!=3) return 2;
    const bool guard = argc==2 || std::string(argv[2])!="literal";
    int n=std::stoi(argv[1]);
    if (n<2 || n>11) return 2;
    std::map<Profile,long long> counts;
    long long classes=0, pairs=0, cut=0;
    std::string line;
    while (std::cin>>line) {
        if (line.size()!=static_cast<size_t>(n*(n-1)/2)) return 2;
        Reader g{};
        int index=0;
        for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j) {
            const char z=line[index++];
            if (z!='0' && z!='1') return 2;
            if (z=='1') g.out[i]|=1u<<j; else g.out[j]|=1u<<i;
        }
        ++classes;
        const unsigned all = (1u<<n)-1;
        unsigned guard_sets[12]{};
        for (int v=0; v<n; ++v) guard_sets[v] = g.guards(all,v);
        for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j) {
            ++pairs;
            if (guard && (!(guard_sets[i] & ~(1u<<j)) || !(guard_sets[j] & ~(1u<<i)))) continue;
            Profile p=g.measure(all,i,j);
            if (g.exceeds) continue;
            ++cut;
            ++counts[p];
        }
    }
    std::cerr<<"n="<<n<<" classes="<<classes<<" marked="<<pairs
             <<" growth_at_most_four="<<cut<<" profiles="<<counts.size()<<"\n";
    for (const auto& [p,count] : counts) {
        for (long long value : p) std::cout<<value<<" ";
        std::cout<<count<<"\n";
    }
}
