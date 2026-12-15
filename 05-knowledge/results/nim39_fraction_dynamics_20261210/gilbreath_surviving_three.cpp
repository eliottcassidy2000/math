// c++ -O3 -std=c++17 gilbreath_surviving_three.cpp -o /tmp/three
// /tmp/three 1000000000
// A prime cutoff includes every gap with both endpoints at most the cutoff.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace std;
using i64 = int64_t;

vector<int> odd_primes(int limit) {
    constexpr int block = 1 << 16;
    vector<int> basis, primes;
    for (int k = 3; i64(k)*k <= limit; k += 2) {
        bool good = true;
        for (int d : basis) {
            if (d*d > k) break;
            if (!(k%d)) { good = false; break; }
        }
        if (good) basis.push_back(k);
    }
    vector<unsigned char> ok(block);
    for (i64 lo=3; lo<=limit; lo+=2*block) {
        fill(ok.begin(),ok.end(),1);
        for (i64 d : basis) {
            if (d*d >= lo+2*block) break;
            i64 a = max(d*d,(lo+d-1)/d*d);
            if (!(a&1)) a+=d;
            for (; a<lo+2*block; a+=2*d) ok[(a-lo)/2]=0;
        }
        for (int j=0; j<block && lo+2*j<=limit; ++j)
            if (ok[j]) primes.push_back(int(lo+2*j));
    }
    return primes;
}

struct Record {
    int depth = -1, x = -1;
    i64 count = 0;
    void add(int t, int i) {
        ++count;
        if (depth<t || (depth==t && i<x)) { depth=t; x=i; }
    }
    void show(const vector<int>& p, const char* name) const {
        cout << name << " count " << count << " last depth " << depth;
        if (depth>=0) {
            // Reconstruct the extremizer independently by backward comparison.
            vector<vector<int>> rows(1);
            for (int j=x;j<=x+depth;++j) rows[0].push_back((p[j+1]-p[j])/2);
            for (int j=1;j<=depth;++j) {
                rows.emplace_back();
                for (int i=0;i<=depth-j;++i)
                    rows[j].push_back(abs(rows[j-1][i]-rows[j-1][i+1]));
            }
            cout << " x " << x << " h " << rows.back()[0] << " reverse (date,loss)";
            int i=0;
            for (int j=depth;j>0;--j) {
                int a=rows[j-1][i], b=rows[j-1][i+1];
                if (a==b) throw logic_error("tie on positive route");
                if (min(a,b)) cout << " (" << j << "," << min(a,b) << ")";
                i+=b>a;
            }
            cout << " source " << p[x+i] << " -> " << p[x+i+1];
        }
        cout << "\n";
    }
};

struct State {
    int h, dates=0, weight=0, loss=0;
    // 1 at step one, then 4 while waiting for the unit drop, then 3.
    int special=0;
};

int main(int argc, char** argv) {
    if (argc!=2) throw invalid_argument("give an inclusive prime cutoff");
    const int limit=stoi(argv[1]);
    if (limit<100) throw invalid_argument("use a cutoff >=100");
    auto p=odd_primes(limit);
    const int N=int(p.size())-1;
    cout << "odd primes " << N+1 << " last " << p.back() << "\n";
    constexpr int chunk=1<<15, cap=512;
    vector<State> row(chunk+cap);
    Record P3,V5,I3,P4,V6,I4,entry,three,unit;
    int streak=0,best=0,start=-1;
    for (int L=0;L<N;L+=chunk) {
        const int len=min(N-L,chunk+cap);
        for (int j=0;j<len;++j) row[j]={(p[L+j+1]-p[L+j])/2};
        for (int t=1;t<len && t<=cap;++t) {
            bool live=false;
            int weight=__builtin_popcount(unsigned(t^(2*t)))/2;
            for (int j=0;j<len-t;++j) {
                int a=row[j].h,b=row[j+1].h,h=abs(a-b);
                if (t==2 && j<chunk) {
                    streak=(h%4)?0:streak+1;
                    if (streak>best) { best=streak; start=L+j-best+1; }
                }
                if (h<2) { row[j].h=h; continue; }
                State s=row[j+(a<b)];
                int m=min(a,b);
                s.h=h;
                s.loss+=m;
                if (m) { ++s.dates; s.weight+=weight; }
                if (t==1) s.special=1;
                else if (t==2) s.special=(h==4 && m)?4:0;
                else if (m) s.special=(s.special==4 && m==1)?3:0;
                row[j]=s;
                live=true;
                if (j>=chunk) continue;
                if (t==cap) throw logic_error("increase cap and overlap");
                if (s.dates<=4) P4.add(t,L+j);
                if (s.weight<=6) V6.add(t,L+j);
                if (s.loss<=4) I4.add(t,L+j);
                if (h<3) continue;
                if (s.dates<=3) P3.add(t,L+j);
                if (s.weight<=5) V5.add(t,L+j);
                if (s.loss<=3) I3.add(t,L+j);
                if (s.special==3) {
                    if (m) entry.add(t,L+j);
                    three.add(t,L+j);
                    if (s.loss==3) unit.add(t,L+j);
                }
            }
            if (!live && t>=2) break;
        }
    }
    cout << "D2 divisible by four max length " << best << " start " << start << "\n";
    P3.show(p,"h>=3 P<=3"); V5.show(p,"h>=3 V<=5"); I3.show(p,"h>=3 loss<=3");
    P4.show(p,"h>=2 P<=4"); V6.show(p,"h>=2 V<=6"); I4.show(p,"h>=2 loss<=4");
    entry.show(p,"1,2,k entry"); three.show(p,"1,2,k survivor");
    unit.show(p,"1,2,k survivor from six");
}
