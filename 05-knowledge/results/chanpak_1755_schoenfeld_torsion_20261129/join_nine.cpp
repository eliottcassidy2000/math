// Read the default upper-triangle ASCII output from gentourng -cq 9.
// Print all distinct eligible (W(1),...,W(6)) profiles.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <string>

using Weight = std::int64_t;
using Profile = std::array<Weight,6>;

Profile profile(const std::string& text) {
    constexpr int n=9, full=(1<<n)-1;
    assert(text.size()==36);
    std::array<int,n> outgoing{};
    int cursor=0;
    for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j) {
        if (text[cursor++]=='1') outgoing[i] |= 1<<j;
        else outgoing[j] |= 1<<i;
    }
    int triangles=84;
    for (int row : outgoing) {
        int degree=__builtin_popcount(unsigned(row));
        triangles -= degree*(degree-1)/2;
    }
    int ending[full+1][n]{};
    int paths[full+1]={1};
    for (int mask=1; mask<=full; ++mask) {
        for (int bits=mask; bits; bits &= bits-1) {
            int i=__builtin_ctz(unsigned(bits));
            int rest=mask^(1<<i);
            int count=(rest==0);
            for (int pred=rest&~outgoing[i]; pred; pred &= pred-1)
                count += ending[rest][__builtin_ctz(unsigned(pred))];
            ending[mask][i]=count;
            paths[mask]+=count;
        }
    }
    Weight w2=0, w3=0;
    for (int mask=0; mask<=full; ++mask) {
        w2 += paths[mask]*paths[full^mask];
        int two_colors=paths[mask]; // empty first color
        for (int sub=mask; sub; sub=(sub-1)&mask)
            two_colors += paths[sub]*paths[mask^sub];
        w3 += Weight(two_colors)*paths[full^mask];
    }
    // W(q)=q^9+a7*q^7+a5*q^5+a3*q^3+a1*q. Remove the two
    // known terms; the remaining three coefficients follow from q=1,2,3.
    Weight a7=2*triangles;
    Weight r1=paths[full]-1-a7, r2=(w2-512-128*a7)/2, r3=(w3-19683-2187*a7)/3;
    Weight a5=((r3-r1)/8-(r2-r1)/3)/5;
    Weight a3=(r2-r1)/3-5*a5, a1=r1-a5-a3;
    Profile result;
    for (int q=1; q<=6; ++q) {
        Weight t=q*q;
        result[q-1]=q*((((t+a7)*t+a5)*t+a3)*t+a1);
    }
    assert(result[0]==paths[full] && result[1]==w2 && result[2]==w3);
    return result;
}

int main() {
    std::ios::sync_with_stdio(false);
    std::set<Profile> distinct;
    int total=0, eligible=0;
    std::string text;
    while (std::cin>>text) {
        Profile values=profile(text);
        ++total;
        Weight divisor=0;
        for (Weight v : values) divisor=std::gcd(divisor,v);
        if (divisor!=1) continue;
        ++eligible;
        distinct.insert(values);
    }
    std::cerr<<"order nine: "<<total<<" strong, "<<eligible<<" eligible, "
             <<distinct.size()<<" profiles\n";
    assert(total==178133 && eligible==112020 && distinct.size()==30265);
    for (const auto& row : distinct) {
        for (Weight v : row) std::cout<<v<<" ";
        std::cout<<"\n";
    }
}
