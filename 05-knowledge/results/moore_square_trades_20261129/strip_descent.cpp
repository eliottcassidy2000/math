// Exact triangle-safe coordinate descent on the 57 branch matching chart.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

constexpr int d = 57, q = 56;
using Row = std::array<uint8_t, q>;
using Grid = std::array<std::array<int,q>,q>;
Row strip[d][d];
uint32_t state = 0xe17ab97b;
uint32_t random_word() {
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return state;
}
template<class T> void shuffle(T &v) {
    for (int i = int(v.size()) - 1; i > 0; --i)
        std::swap(v[i], v[random_word() % (i + 1)]);
}
void install(int i, int j, const Row& row) {
    strip[i][j] = row;
    std::array<bool,q> seen{};
    for (int x = 0; x < q; ++x) {
        assert(row[x] < q && !seen[row[x]]);
        seen[row[x]] = true;
        strip[j][i][row[x]] = x;
    }
}
void pentagon_seed() {
    // Same starting board and generator order as the earlier JavaScript replay.
    std::array<int,5> m = {5,6,5,6,6};
    std::array<std::vector<int>,5> groups;
    int t = 0;
    for (int a = 0; a < 5; ++a)
        for (int z = 0; z < m[(a+4)%5]+m[a]; ++z) groups[a].push_back(t++);
    for (int i = 0; i < d; ++i) for (int j = i+1; j < d; ++j) {
        auto l = groups, r = groups;
        for (auto& v:l) shuffle(v);
        for (auto& v:r) shuffle(v);
        Row f{};
        for (int a = 0; a < 5; ++a) for (int z = 0; z < m[a]; ++z) {
            int b = (a+1)%5;
            f[l[a].back()] = r[b].back(); l[a].pop_back(); r[b].pop_back();
            f[l[b].back()] = r[a].back(); l[b].pop_back(); r[a].pop_back();
        }
        install(i,j,f);
    }
}
long long census() {
    long long twice = 0;
    for (int i = 0; i < d; ++i) for (int j = i+1; j < d; ++j) {
        Grid mult{};
        for (int h = 0; h < d; ++h) if (h != i && h != j) {
            for (int x = 0; x < q; ++x) {
                int y = strip[h][j][strip[i][h][x]];
                twice += mult[x][y]++;
            }
        }
        for (int x=0; x<q; ++x) assert(mult[x][strip[i][j][x]] == 0);
    }
    assert(twice % 2 == 0);
    return twice / 2;
}
Row min_assignment(const Grid& cost) {
    // Hungarian primal-dual augmentations. Row/column zero is a dummy.
    std::array<int,q+1> u{}, v{}, owner{}, pred{};
    for (int row=1; row<=q; ++row) {
        owner[0] = row;
        int j = 0;
        std::array<int,q+1> slack;
        slack.fill(100000000);
        std::array<bool,q+1> used{};
        do {
            used[j] = true;
            int i = owner[j], next = -1, delta = 100000000;
            for (int k=1; k<=q; ++k) if (!used[k]) {
                int gap = cost[i-1][k-1] - u[i] - v[k];
                if (gap < slack[k]) { slack[k] = gap; pred[k] = j; }
                if (slack[k] < delta) { delta = slack[k]; next = k; }
            }
            for (int k=0; k<=q; ++k) {
                if (used[k]) { u[owner[k]] += delta; v[k] -= delta; }
                else slack[k] -= delta;
            }
            j = next;
        } while (owner[j]);
        do {
            int k = pred[j]; owner[j] = owner[k]; j = k;
        } while (j);
    }
    Row result{};
    for (int k=1; k<=q; ++k) result[owner[k]-1] = k-1;
    return result;
}
struct Step { int decrease = 0, cycles = 0, neutral = 0; };
Step optimize(int i, int j, bool allow_ties = false) {
    Grid cost{};
    for (int h=0; h<d; ++h) if (h!=i && h!=j) {
        for (int k=0; k<d; ++k) if (k!=i && k!=j && k!=h) {
            const Row &a=strip[i][h], &b=strip[h][k], &c=strip[k][j];
            for (int x=0; x<q; ++x) ++cost[x][c[b[a[x]]]];
        }
    }
    for (int h=0; h<d; ++h) if (h!=i && h!=j)
        for (int x=0; x<q; ++x) cost[x][strip[h][j][strip[i][h][x]]] = 1000000;
    Row f;
    if(allow_ties) {
        Row rows,cols;
        std::iota(rows.begin(),rows.end(),0);
        std::iota(cols.begin(),cols.end(),0);
        shuffle(rows); shuffle(cols);
        Grid reordered;
        for(int x=0;x<q;++x)for(int y=0;y<q;++y)reordered[x][y]=cost[rows[x]][cols[y]];
        Row solution=min_assignment(reordered);
        for(int x=0;x<q;++x)f[rows[x]]=cols[solution[x]];
    } else f=min_assignment(cost);
    const Row old=strip[i][j], inv=strip[j][i];
    std::array<bool,q> done{};
    Step step;
    for (int x=0; x<q; ++x) if (!done[x]) {
        int a=x, gain=0;
        do {
            done[a]=true;
            assert(cost[a][f[a]] < 1000000);
            gain += cost[a][old[a]] - cost[a][f[a]];
            a=inv[f[a]];
        } while(a!=x);
        assert(gain>=0);
        if (gain>0 || (allow_ties && f[x]!=old[x] && random_word()%2==0)) {
            if(gain>0)++step.cycles;
            else ++step.neutral;
            step.decrease += gain;
            do {strip[i][j][a]=f[a]; strip[j][i][f[a]]=a; a=inv[f[a]];} while(a!=x);
        }
    }
    return step;
}
#include "coupled.hpp"

int main(int argc, char **argv) {
    const int rounds=argc>1 ? std::atoi(argv[1]) : 8;
    pentagon_seed();
    long long sq=census();
    assert(sq==2237712);
    std::vector<std::pair<int,int>> pairs;
    for(int i=0;i<d;++i)for(int j=i+1;j<d;++j)pairs.emplace_back(i,j);
    std::cout<<"Initial "<<sq<<std::endl;
    long long cycles=0;
    for(int t=1;t<=rounds;++t) {
        shuffle(pairs);
        int changed=0;
        for(auto [i,j]:pairs) {
            auto move=optimize(i,j);
            changed+=move.cycles>0; cycles+=move.cycles; sq-=move.decrease;
        }
        assert(sq==census());
        std::cout<<t<<" "<<sq<<" "<<changed<<" "<<cycles<<std::endl;
        if(!changed)break;
    }
    if(argc>4) {
        std::ifstream data(argv[4],std::ios::binary);
        for(int i=0;i<d;++i)for(int j=i+1;j<d;++j){
            Row row{};
            data.read(reinterpret_cast<char*>(row.data()),q);
            if(!data)return 1;
            install(i,j,row);
        }
        sq=census();
    }
    const int epochs=argc>3 ? std::atoi(argv[3]) : 0;
    for(int epoch=0;epoch<epochs;++epoch) {
        CoupledTrades solver;
        std::vector<std::array<int,3>> sources;
        for(int i=0;i<d;++i)for(int x=0;x<q;++x)for(int y=x+1;y<q;++y)
            sources.push_back({i,x,y});
        shuffle(sources);
        int changed=0;
        for(auto [i,x,y]:sources) {
            auto move=solver.trade(i,x,y);
            if(move.gain) {
                if(!changed && !epoch)std::cout<<"First coupled "<<i<<" "<<x<<" "<<y
                    <<" width "<<move.width<<" gain "<<move.gain<<std::endl;
                ++changed; sq-=move.gain;
            }
        }
        assert(sq==census());
        std::cout<<"Coupled "<<epoch+1<<" squares "<<sq<<" trades "<<changed<<std::endl;
        if(!changed)break;
    }
    // Optional pinned strips preserve two explicit return permutations at branch 0.
    if (argc > 6) {
        if (argc != 8) return 2;
        int i = std::atoi(argv[6]), j = std::atoi(argv[7]);
        if (i < 3 || i >= j || j >= d || epochs != 0) return 2;
        auto pinned = [i,j](std::pair<int,int> ends) {
            auto [a,b] = ends;
            return (a == 0 && (b == 1 || b == 2 || b == i || b == j))
                || (a == 1 && b == 2) || (a == i && b == j);
        };
        pairs.erase(std::remove_if(pairs.begin(), pairs.end(), pinned), pairs.end());
    }
    const int tie_rounds=argc>5 ? std::atoi(argv[5]) : 0;
    long long neutral=0, positive=0;
    for(int t=1;t<=tie_rounds;++t) {
        shuffle(pairs);
        for(auto [i,j]:pairs) {
            auto move=optimize(i,j,true);
            neutral+=move.neutral; positive+=move.cycles; sq-=move.decrease;
        }
        assert(sq==census());
        if(t<=3 || t%10==0 || t==tie_rounds)
            std::cout<<"Neutral pass "<<t<<" squares "<<sq<<" improving "<<positive
                     <<" ties "<<neutral<<std::endl;
    }
    if(argc>2) {
        std::ofstream data(argv[2],std::ios::binary);
        for(int i=0;i<d;++i)for(int j=i+1;j<d;++j)
            data.write(reinterpret_cast<const char*>(strip[i][j].data()),q);
        if(!data) return 1;
    }
}
