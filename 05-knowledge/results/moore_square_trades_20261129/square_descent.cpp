// Degree-preserving reciprocal trades on 3,250 marked-cycle labels.
// Build: c++ -std=c++17 -O3 square_descent.cpp -o /tmp/square_descent
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <memory>
#include <numeric>
#include <string>
#include <vector>

constexpr int half = 1625, order = 3250, degree = 57;
using U64 = std::uint64_t;
using I64 = std::int64_t;
std::uint64_t state = 123456789;

unsigned random_below(unsigned n) {
    state ^= state << 13;
    state ^= state >> 7;
    state ^= state << 17;
    return (state >> 16) % n;
}

int choose_two(int n) { return n * (n - 1) / 2; }

struct DifferenceSet {
    std::array<int, degree> offsets{};
    std::array<int, half> count{};
    std::array<bool, half> exists{};
    I64 score = 0;

    void alter_difference(int x, int delta) {
        score -= choose_two(count[x]);
        count[x] += delta;
        score += choose_two(count[x]);
    }
    void alter_offset(int pos, int a, int delta) {
        for (int j = 0; j < degree; ++j) if (j != pos) {
            int x = (a - offsets[j] + half) % half;
            alter_difference(x, delta);
            alter_difference(half - x, delta);
        }
    }
    DifferenceSet() {
        for (int i = 0; i < degree; ++i) { offsets[i] = i; exists[i] = true; }
        for (int i : offsets) for (int j : offsets)
            if (i != j) alter_difference((i - j + half) % half, 1);
    }
    void optimize(unsigned attempts) {
        unsigned accepted = 0;
        for (unsigned t = 0; t < attempts; ++t) {
            int i = random_below(degree), a = random_below(half), b = offsets[i];
            if (exists[a]) continue;
            auto old = score;
            alter_offset(i, b, -1);
            alter_offset(i, a, 1);
            if (score < old) {
                ++accepted; offsets[i] = a; exists[a] = true; exists[b] = false;
            } else {
                alter_offset(i, a, -1);
                alter_offset(i, b, 1);
                assert(score == old);
            }
        }
        std::cout << "cyclic trades " << accepted << ", squares " << score * half / 2 << '\n';
    }
};

struct Graph {
    std::array<std::array<unsigned short, degree>, order> row{};
    std::vector<unsigned char> adjacent, common;
    I64 squares = 0;

    unsigned char &at(std::vector<unsigned char> &m, int a, int b) {
        return m[a*order + b];
    }
    void link(int u, int v, int delta) {
        at(adjacent,u,v) = at(adjacent,v,u) = delta > 0;
    }
    Graph() : adjacent(order*order, 0), common(order*order, 0) {}

    void interval_seed(const std::array<int, degree> &offsets) {
        for (int i=0; i<half; ++i) for (int j=0; j<degree; ++j) {
            int h = half + (i + offsets[j]) % half;
            row[i][j] = h;
            row[h][j] = i;
            link(i,h,1);
        }
        finish_seed();
    }
    static int slot(int i, int j) { return 1 + j - (j > i); }
    using Offsets = std::array<std::array<int,degree>,degree>;

    void chart_seed(const Offsets &offsets) {
        constexpr int q=degree-1;
        for (int i=0; i<degree; ++i) {
            int head=1+i;
            row[0][i]=head; row[head][0]=0; link(0,head,1);
            for (int x=0; x<q; ++x) {
                int leaf=1+degree+q*i+x;
                row[head][x+1]=leaf; row[leaf][0]=head; link(head,leaf,1);
                for (int j=i+1; j<degree; ++j) {
                    int other=1+degree+q*j+(x+offsets[i][j])%q;
                    row[leaf][slot(i,j)]=other;
                    row[other][slot(j,i)]=leaf;
                    link(leaf,other,1);
                }
            }
        }
        finish_seed();
    }
    void finish_seed() {
        for (const auto &neighbors : row) for (int a : neighbors)
            for (int b : neighbors) ++at(common,a,b);
        squares = independent_square_count();
    }

    I64 independent_square_count() {
        I64 collisions = 0;
        for (int u=0; u<order; ++u) {
            std::array<int,order> seen{};
            for (int v : row[u]) {
                assert(at(adjacent,u,v));
                for (int w : row[v]) ++seen[w];
            }
            for (int w=0; w<order; ++w) {
                assert(seen[w] == at(common,u,w));
                if (w == u) { assert(seen[w] == degree); continue; }
                if (at(adjacent,u,w)) assert(seen[w] == 0);
                collisions += choose_two(seen[w]);
            }
        }
        assert(collisions % 4 == 0);
        return collisions / 4;
    }
    int length_three(int a, int b) {
        int sum=0;
        const auto *counts=common.data()+b*order;
        for (int w : row[a]) sum += counts[w];
        return sum;
    }
    void replace_neighbor(int u, int old, int fresh) {
        for (auto &v : row[u]) {
            if (v==old) continue;
            --at(common,v,old); --at(common,old,v);
            ++at(common,v,fresh); ++at(common,fresh,v);
        }
        *std::find(row[u].begin(),row[u].end(),old)=fresh;
    }
    bool attempt() {
        int u=random_below(order), x=random_below(order);
        if (u==x || at(adjacent,u,x) || at(common,u,x)) return false;
        int v=row[u][random_below(degree)], y=row[x][random_below(degree)];
        return switch_edges(u,v,x,y);
    }
    bool attempt_chart() {
        int i=random_below(degree), j=random_below(degree-1);
        if (j>=i) ++j;
        int a=random_below(degree-1), b=random_below(degree-2);
        if (b>=a) ++b;
        int u=1+degree+(degree-1)*i+a, y=1+degree+(degree-1)*i+b;
        int v=row[u][slot(i,j)], x=row[y][slot(i,j)];
        if (at(common,u,x)) return false;
        return switch_edges(u,v,x,y);
    }
    bool switch_edges(int u,int v,int x,int y) {
        if (v==y || at(adjacent,v,y) || at(common,v,y)
            || at(adjacent,u,y) || at(adjacent,v,x)) return false;
        // Length-three walks across an edge include 2d-1 backtracks.
        int old = length_three(u,v) + length_three(x,y) - 2*(2*degree-1);
        int fresh = length_three(u,x) + length_three(v,y)
                  - 2*(at(common,v,x)+at(common,u,y));
        if (fresh >= old) return false;
        replace_neighbor(u,v,x);
        replace_neighbor(v,u,y);
        replace_neighbor(x,y,u);
        replace_neighbor(y,x,v);
        link(u,v,-1); link(x,y,-1); link(u,x,1); link(v,y,1);
        squares += fresh - old;
        return true;
    }
    U64 fingerprint() {
        U64 digest=1469598103934665603ULL;
        for (int i=0; i<order; ++i) for (int j=i+1; j<order; ++j)
            if (at(adjacent,i,j)) {
                digest ^= U64(i)*order+j;
                digest *= 1099511628211ULL;
            }
        return digest;
    }
    static constexpr int q=degree-1;
    using Perm = std::array<int,q>;
    using Prices = std::array<Perm,q>;

    int leaf(int i,int x) const { return 1+degree+q*i+x; }
    Perm matching(int i,int j) const {
        Perm f{};
        for(int x=0;x<q;++x) f[x]=row[leaf(i,x)][slot(i,j)]-leaf(j,0);
        return f;
    }
    void change_matching(int i,int j,const Perm &f) {
        auto old=matching(i,j);
        Perm inv{},oldinv{};
        for(int x=0;x<q;++x) { inv[f[x]]=x; oldinv[old[x]]=x; }
        for(int x=0;x<q;++x) if(f[x]!=old[x]) {
            int u=leaf(i,x);
            link(u,leaf(j,old[x]),-1); link(u,leaf(j,f[x]),1);
            replace_neighbor(u,leaf(j,old[x]),leaf(j,f[x]));
        }
        for(int y=0;y<q;++y) if(inv[y]!=oldinv[y])
            replace_neighbor(leaf(j,y),leaf(i,oldinv[y]),leaf(i,inv[y]));
    }
    Prices prices(int i,int j) {
        Prices P{};
        auto f=matching(i,j);
        for(int x=0;x<q;++x) {
            int u=leaf(i,x);
            for(int k=0;k<degree;++k) if(k!=i && k!=j) {
                int neighbor=row[u][slot(i,k)];
                const auto *count=common.data()+neighbor*order+leaf(j,0);
                for(int y=0;y<q;++y) P[x][y]+=count[y];
            }
            P[x][f[x]]-=degree-2;
            for(int y=0;y<q;++y) if(at(common,u,leaf(j,y))) P[x][y]=100000;
        }
        return P;
    }
    static Perm minimum_assignment(const Prices &P) {
        // Hungarian shortest augmenting paths; p[col] is the assigned row.
        std::array<int,q+1> u{},v{},p{},previous{};
        for(int i=1;i<=q;++i) {
            p[0]=i;
            std::array<int,q+1> slack; slack.fill(10000000);
            std::array<bool,q+1> used{};
            int j0=0;
            do {
                used[j0]=true; int i0=p[j0],step=10000000,j1=0;
                for(int j=1;j<=q;++j) if(!used[j]){
                    int c=P[i0-1][j-1]-u[i0]-v[j];
                    if(c<slack[j]){ slack[j]=c;previous[j]=j0; }
                    if(slack[j]<step){step=slack[j];j1=j;}
                }
                for(int j=0;j<=q;++j) {
                    if(used[j]) {u[p[j]]+=step;v[j]-=step;}
                    else slack[j]-=step;
                }
                j0=j1;
            }while(p[j0]!=0);
            do {
                int j1=previous[j0];p[j0]=p[j1];j0=j1;
            }while(j0!=0);
        }
        Perm f{};
        for(int j=1;j<=q;++j) f[p[j]-1]=j-1;
        return f;
    }
    int improve_board(int i,int j,bool neutral) {
        auto P=prices(i,j);auto current=matching(i,j);
        auto f=minimum_assignment(P); int gain=0;
        for(int x=0;x<q;++x) {
            assert(P[x][f[x]]<100000);
            gain+=P[x][current[x]]-P[x][f[x]];
        }
        assert(gain>=0);
        if(gain>0 || (neutral && current!=f)) change_matching(i,j,f);
        squares-=gain;
        return gain;
    }
    void sweep(int passes) {
        std::vector<std::pair<int,int>> edges;
        for(int i=0;i<degree;++i)for(int j=i+1;j<degree;++j)edges.emplace_back(i,j);
        int good=0;
        for(int t=0;t<passes;++t) {
            for(int z=edges.size()-1;z>0;--z)std::swap(edges[z],edges[random_below(z+1)]);
            for(auto [i,j]: edges) good+=improve_board(i,j,true)>0;
            assert(independent_square_count()==squares);
            std::cout<<"assignment pass "<<t+1<<", improving permutations "<<good
                     <<", squares "<<squares<<", digest "<<fingerprint()<<std::endl;
        }
    }

};

struct CyclicChart {
    static constexpr int q=degree-1;
    Graph::Offsets a{};
    int strict=0, neutral=0;
    void set(int i,int j,int t) { a[i][j]=t; a[j][i]=(q-t)%q; }
    CyclicChart() {
        for (int i=0; i<degree; ++i)
            for (int j=i+1; j<degree; ++j) set(i,j,1);
    }
    void profile(int i,int j,std::array<int,q> &count,std::array<bool,q> &forbid) {
        for (int k=0; k<degree; ++k) if(k!=i && k!=j) {
            int u=a[i][k];
            forbid[(u+a[k][j])%q]=true;
            for (int l=0; l<degree; ++l)
                if(l!=i && l!=j && l!=k) ++count[(u+a[k][l]+a[l][j])%q];
        }
    }
    int base_squares() {
        int incidences=0;
        for(int i=0; i<degree; ++i) for(int j=i+1;j<degree;++j) {
            std::array<int,q> c{}; std::array<bool,q> f{};
            profile(i,j,c,f); assert(!f[a[i][j]]); incidences+=c[a[i][j]];
        }
        assert(incidences%4==0); return incidences/4;
    }
    void optimize(int sweeps) {
        std::vector<std::pair<int,int>> edges;
        for (int i=0;i<degree;++i) for(int j=i+1;j<degree;++j) edges.emplace_back(i,j);
        int value=base_squares();
        std::cout<<"initial chart squares "<<q*value<<std::endl;
        for(int pass=0;pass<sweeps;++pass) {
            for (int z=edges.size()-1;z>0;--z) std::swap(edges[z],edges[random_below(z+1)]);
            for(auto [i,j]: edges){
                std::array<int,q> count{}; std::array<bool,q> forbid{};
                profile(i,j,count,forbid);
                int old=a[i][j], least=count[old], best=old, ties=1;
                for(int t=0;t<q;++t) if(t!=old && !forbid[t]){
                    if(count[t]<least){least=count[t];best=t;ties=1;}
                    else if(count[t]==least && random_below(++ties)==0) best=t;
                }
                if(best!=old) {
                    set(i,j,best); value+=least-count[old];
                    if(least<count[old]) ++strict; else ++neutral;
                }
            }
        }
        assert(value==base_squares());
        std::cout<<"chart translation trades "<<strict<<" strict, "<<neutral
                 <<" neutral, squares "<<q*value<<std::endl;
    }
};

#include "translation_cut.hpp"

int improve_star(CyclicChart& chart, int center) {
    auto search = std::make_unique<StarWord>(chart, center);
    search->solve(3);
    if (search->best_delta >= 0) return 0;
    for (int j = 0; j < degree; ++j)
        if (j != center) chart.set(center, j, search->best[j]);
    return search->best_delta;
}

int resume_stars(int argc, char** argv) {
    if (argc != 7) return 2;
    std::ifstream input(argv[2], std::ios::binary);
    CyclicChart chart;
    for (int i = 0; i < degree; ++i) for (int j = i + 1; j < degree; ++j) {
        int phase = input.get();
        if (phase < 0 || phase >= 56) return 2;
        chart.set(i, j, phase);
        for (int x = 1; x < 56; ++x)
            if (input.get() != (phase + x) % 56) return 2;
    }
    state = std::stoull(argv[3]);
    int rounds = std::stoi(argv[4]), sweeps = std::stoi(argv[5]);
    std::array<int,degree> centers;
    std::iota(centers.begin(), centers.end(), 0);
    for (int r = 0; r < rounds; ++r) {
        for (int k = degree - 1; k > 0; --k)
            std::swap(centers[k], centers[random_below(k + 1)]);
        if (sweeps) chart.optimize(sweeps);
        int expected = chart.base_squares();
        for (int center : centers) expected += improve_star(chart, center);
        assert(chart.base_squares() == expected);
    }
    Graph graph;
    graph.chart_seed(chart.a);
    assert(graph.independent_square_count() == 56 * chart.base_squares());
    std::ofstream output(argv[6], std::ios::binary);
    for (int i = 0; i < degree; ++i) for (int j = i + 1; j < degree; ++j)
        for (int x : graph.matching(i,j)) output.put(static_cast<char>(x));
    std::cout << "Final disjointness squares " << graph.squares << std::endl;
    return output ? 0 : 1;
}

int main(int argc, char **argv) {
    std::string mode = argc > 1 ? argv[1] : "interval";
    if (mode == "resume-star") return resume_stars(argc, argv);
    bool word = mode == "star";
    bool cut = mode == "cut" || word;
    bool exact = mode == "assignment" || mode == "early" || cut;
    bool rooted = mode == "rooted" || exact;
    int blocks = argc > 2 ? std::atoi(argv[2]) : 12;
    Graph graph;
    if(rooted){
        state=2878634918321ULL;
        CyclicChart chart;
        chart.optimize(mode == "early" ? 1 : 150);
        if(cut){
            int before=chart.base_squares();
            for(int u=0; u<blocks; ++u) {
                if(word){
                    int improvements=0;
                    for(int w=0;w<degree;++w){
                        int delta = improve_star(chart, w);
                        before += delta;
                        if (delta < 0) ++improvements;
                    }
                    assert(chart.base_squares()==before);
                    std::cout<<"star word round "<<u+1<<" improvements "<<improvements<<" squares "<<56*before<<std::endl;
                    if(!improvements)break;
                    chart.optimize(8);before=chart.base_squares();continue;
                }
                auto search=std::make_unique<CutSearch>(chart);
                auto move=search->best_move();
                if(move.delta==0)break;
                std::cout<<"cut "<<u+1<<" center "<<move.center<<" shift "<<move.shift
                         <<" size "<<__builtin_popcountll(move.changed)<<" mask "<<move.changed
                         <<" square change "<<56*move.delta<<std::endl;
                for(auto group=move.changed;group;group&=group-1){
                    int j=__builtin_ctzll(group);
                    chart.set(move.center,j,(chart.a[move.center][j]+move.shift)%56);
                }
                assert(chart.base_squares()==before+move.delta);
                chart.optimize(8);
                before=chart.base_squares();
            }
        }
        graph.chart_seed(chart.a);
        assert(graph.squares==(degree-1)*chart.base_squares());
        if(mode=="assignment"){
            certify_trap(chart);
            auto f=graph.matching(46,15), g=graph.matching(46,11);
            for(int x=0;x<56;x+=8){f[x]=(x+52)%56;g[x]=(x+32)%56;}
            graph.change_matching(46,15,f);graph.change_matching(46,11,g);
            assert(graph.independent_square_count()==787577);
            auto h=graph.matching(38,33),t=graph.matching(38,19);
            for(int x=0;x<56;x+=2){h[x]=(x+45)%56;t[x]=x;}
            graph.change_matching(38,33,h);graph.change_matching(38,19,t);
            graph.squares=graph.independent_square_count();
            std::cout<<"two synchronized trades, squares "<<graph.squares<<std::endl;
        }
        if(exact){
            if(!cut)graph.sweep(blocks);
            if(argc>3){
                std::ofstream file(argv[3],std::ios::binary);
                for(int i=0;i<degree;++i)for(int j=i+1;j<degree;++j)
                    for(int v:graph.matching(i,j)) file.put(static_cast<char>(v));
                assert(file.good());
            }
            return 0;
        }
    }else{
        DifferenceSet data;
        std::cout << "initial squares " << data.score * half / 2 << std::endl;
        if(mode!="rawinterval") data.optimize(120000);
        graph.interval_seed(data.offsets);
        assert(graph.squares == data.score * half / 2);
    }
    unsigned accepted=0;
    for (int j=0; j<blocks; ++j) {
        for (int t=0; t<1000000; ++t)
            accepted+=rooted ? graph.attempt_chart() : graph.attempt();
        if(j<3 || j+1==blocks || (j+1)%20==0){
            assert(graph.independent_square_count() == graph.squares);
            std::cout << "proposals " << (j+1) << "M, physical trades " << accepted
                      << ", squares " << graph.squares << ", digest " << graph.fingerprint() << std::endl;
        }
    }
}
