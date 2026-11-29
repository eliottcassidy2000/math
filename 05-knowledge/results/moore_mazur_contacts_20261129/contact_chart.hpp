#pragma once
// Exact local square prices for voltage trades in the reciprocal Moore chart.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace contact {
constexpr int n=57, q=56;
int mod(int a) {return a<0 ? a+q : a>=q ? a-q : a;}
using Board=std::array<std::array<int,n>,n>;
using Layers=std::array<std::array<std::array<short,q>,n>,n>;
struct Chart {
    Board shift;
    Layers twos{},threes{};
    int squares=0;

    explicit Chart(const Board& input):shift(input) {
        for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) {
            for(int k=0;k<n;++k) if(k!=i && k!=j) {
                int s=mod(shift[i][k]+shift[k][j]);
                squares+=twos[i][j][s]++;
                ++twos[j][i][mod(-s)];
                for(int l=0;l<n;++l) if(l!=i && l!=j && l!=k) {
                    int u=mod(mod(shift[i][k]+shift[k][l])+shift[l][j]);
                    ++threes[i][j][u]; ++threes[j][i][mod(-u)];
                }
            }
            assert(twos[i][j][shift[i][j]]==0);
        }
        assert(squares%2==0);squares/=2;
    }
    void change(Layers& paths,int u,int v,int old,int delta) {
        int fresh=mod(old+delta);
        --paths[u][v][old];++paths[u][v][fresh];
        --paths[v][u][mod(-old)];++paths[v][u][mod(-fresh)];
    }
    void install(int i,int j,int fresh) {
        int old=shift[i][j],delta=fresh-old;
        assert(twos[i][j][fresh]==0);
        squares+=threes[i][j][fresh]-threes[i][j][old];
        // Enumerate each unoriented path containing i->j in that direction.
        for(int k=0;k<n;++k) if(k!=i && k!=j) {
            int left=mod(shift[k][i]+old),right=mod(old+shift[j][k]);
            change(twos,k,j,left,delta); change(twos,i,k,right,delta);
            for(int l=0;l<n;++l) if(l!=i && l!=j && l!=k) {
                change(threes,k,l,mod(left+shift[j][l]),delta);
                change(threes,l,j,mod(shift[l][k]+left),delta);
                change(threes,i,l,mod(right+shift[k][l]),delta);
            }
        }
        shift[i][j]=fresh;shift[j][i]=mod(-fresh);
    }
};
constexpr int exceptional_left=25, exceptional_right=56, separation=11;
bool pinned(int i,int j) {
    return (i==0 && (j==1 || j==2 || j==exceptional_left || j==exceptional_right))
        || (i==1 && j==2) || (i==exceptional_left && j==exceptional_right);
}
int physical_score(const Chart& chart,bool twist) {
    const int score=q*chart.squares;
    if(!twist)return score;
    const int phase=chart.shift[exceptional_left][exceptional_right];
    const auto& price=chart.threes[exceptional_left][exceptional_right];
    return score+price[mod(phase+separation)]+price[mod(phase-separation)]-2*price[phase];
}
std::array<short,q> forbidden(const Chart& chart,int i,int j,bool twist) {
    auto blocked=chart.twos[i][j];
    bool left=(i==exceptional_left || j==exceptional_left);
    bool right=(i==exceptional_right || j==exceptional_right);
    if(twist && left!=right){
        int other=left ? exceptional_right : exceptional_left;
        int through=mod(chart.shift[i][other]+chart.shift[other][j]);
        blocked[mod(through+separation)]=blocked[mod(through-separation)]=1;
    }
    return blocked;
}
struct Random {
    std::uint64_t s;
    unsigned below(unsigned n) {s^=s<<13; s^=s>>7; s^=s<<17;return (s>>16)%n;}
};
void save(const Board& board,const std::string& out) {
    std::ofstream f(out);
    for(int i=0;i<n-1;++i) {for(int j=i+1;j<n;++j)f<<board[i][j]<<(j==n-1?'\n':' ');}
    if(!f)std::exit(2);
}
Board read(const std::string& in) {
    std::ifstream f(in); Board b{};
    for(int i=0;i<n;++i)for(int j=i+1;j<n;++j) {
        int a=-1;f>>a;if(!f || a<0 || a>=q)std::exit(2);
        b[i][j]=a;b[j][i]=mod(-a);
    }
    return b;
}
}
