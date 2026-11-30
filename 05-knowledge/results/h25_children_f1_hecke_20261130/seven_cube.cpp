#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using Row = std::array<int,7>;
using Table = std::array<Row,128>;
const int full = 127;

struct Counts {
    int core;
    std::array<int,128> extension{};
};

Counts count(int mask) {
    // A set bit of apex convention m means that old vertex i beats the apex.
    Row out{};
    int t = 0;
    for (int i=0;i<7;++i) for (int j=i+1;j<7;++j,++t) {
        if (mask & (1<<t)) out[i] |= 1<<j;
        else out[j] |= 1<<i;
    }
    Table end{}, start{};
    for (int s=1;s<=full;++s) for (int i=0;i<7;++i) if (s & (1<<i)) {
        int r=s^(1<<i);
        if (!r) { end[s][i]=start[s][i]=1; continue; }
        for (int j=0;j<7;++j) if (r & (1<<j)) {
            if (out[i] & (1<<j)) start[s][i]+=start[r][j];
            else end[s][i]+=end[r][j];
        }
    }
    Counts result{};
    for (int k : end[full]) result.core+=k;
    Row terms[7]{};
    for (int s=1;s<full;++s) for (int i=0;i<7;++i) for (int j=0;j<7;++j) {
        terms[i][j]+=end[s][i]*start[full^s][j];
    }
    for (int m=0;m<=full;++m) for (int i=0;i<7;++i) {
        if (m & (1<<i)) {
            result.extension[m]+=end[full][i];
            for (int j=0;j<7;++j) if (!(m & (1<<j))) {
                result.extension[m]+=terms[i][j];
            }
        } else result.extension[m]+=start[full][i];
    }
    return result;
}

// Independent subset recurrence directly on the full eight-vertex witness.
int recoverable_deletions(int mask, int apex, int target) {
    std::array<int,8> pred{};
    int t=0;
    for (int i=0;i<7;++i) {
        for (int j=i+1;j<7;++j,++t) {
            if (mask & (1<<t)) pred[j] |= 1<<i;
            else pred[i] |= 1<<j;
        }
        if (apex & (1<<i)) pred[7] |= 1<<i;
        else pred[i] |= 1<<7;
    }
    std::array<std::array<int,8>,256> dp{};
    std::array<int,256> totals{};
    for (int s=1;s<=255;++s) for (int i=0;i<8;++i) if (s & (1<<i)) {
        int r=s^(1<<i);
        if (r==0) dp[s][i]=1;
        for (int js=r & pred[i];js;js&=js-1)
            dp[s][i]+=dp[r][__builtin_ctz(js)];
        totals[s]+=dp[s][i];
    }
    assert(totals[255]==7*target);
    int deletes=0;
    for (int i=0;i<8;++i) if (totals[255^(1<<i)]==target) deletes|=1<<i;
    return deletes;
}

int main(int argc, char** argv) {
    int radius=argc==1 ? 2 : std::stoi(argv[1]);
    assert(radius==2 || radius==3);
    std::array<int,3> rails{1310740,4099,33536};
    std::vector<int> repairs{0};
    for (int i=0;i<21;++i) {
        repairs.push_back(1<<i);
        for (int j=i+1;j<21;++j) {
            repairs.push_back((1<<i)|(1<<j));
            if (radius==3) for (int k=j+1;k<21;++k)
                repairs.push_back((1<<i)|(1<<j)|(1<<k));
        }
    }
    int controls=0;
    for (int d=0;d<8;++d) {
        int mask=278;
        for (int k=0;k<3;++k) if (d & (1<<k)) mask^=rails[k];
        auto h=count(mask).core;
        assert(h==25+2*d);
        for (int repair : repairs) {
            auto c=count(mask^repair);
            assert(c.extension[0]==c.core && c.extension[127]==c.core);
            for (int m=0;m<=full;++m) if (c.extension[m]==7*h)
                std::cout<<d<<" "<<repair<<" "<<m<<" "<<c.core<<" "<<recoverable_deletions(mask^repair,m,h)<<"\n";
            ++controls;
        }
    }
    assert(controls==8*(232+(radius==3 ? 1330 : 0)));
}
