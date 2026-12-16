// C++17 with 128-bit integers (GCC or Clang). A local certificate on every 22-site state, with blind extensions.
// Low bit is the first site east of a constant black boundary.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

constexpr int width = 22, N = 1 << width;
using Table = std::vector<int>;
void check(bool valid) {
    if (!valid) std::abort();
}

int tick(int x, int bit, int boundary = 1) {
    return ((2*x + boundary) ^ (x | (x >> 1) | (bit << (width-1)))) & (N-1);
}

// A step either drops two settled cells or consumes one tick.
// Allow stopping only just after a drop. The edge weights are -17 and +2.
int improve(const Table& h, int x) {
    if ((x & 3) == 2) {
        int best = 0;
        for (int y=x/4; y<N; y+=N/4) best = std::max(best,h[y]);
        return best-17;
    }
    return 2+std::max(h[tick(x,0)],h[tick(x,1)]);
}

Table potential() {
    Table h(N,-17);
    int round = 0;
    for (;;) {
        check(++round <= 100);
        bool changed = false;
        for (int x=0; x<N; ++x) {
            int v = improve(h,x);
            if (v > h[x]) { h[x]=v; changed=true; }
        }
        if (!changed) break;
    }
    std::printf("width %d, states %d, sweeps %d\n",width,N,round);
    return h;
}

// Independently regenerate each edge using one Boolean update per cell.
// Checking inequalities is sufficient, irrespective of the solver above.
void verify(const Table& h) {
    int lo=100, hi=-100;
    long long arcs=0;
    for (int x=0; x<N; ++x) {
        lo=std::min(lo,h[x]); hi=std::max(hi,h[x]);
        if (!(x&1) && (x&2)) {
            check(h[x]>=-17);
            for (int b=0;b<4;++b) {
                int y=(x|(b<<width))>>2;
                check(h[x]>=h[y]-17);
                ++arcs;
            }
        } else {
            for (int b=0;b<2;++b) {
                int row=(b<<(width+1))+(x<<1)+1, y=0;
                for (int i=0;i<width;++i) {
                    int left=(row>>i)&1;
                    int gate=((row>>(i+1))&3)!=0;
                    y|=(left^gate)<<i;
                }
                check(h[x]>=2+h[y]);
                ++arcs;
            }
        }
    }
    check(lo==-17 && hi==6 && arcs==5LL*N/2);
    std::printf("range %d..%d, edge tests %lld\n",lo,hi,arcs);
}

// A closed walk attains this slope in the finite graph.
// The digits select the top output bit on ticks and two new bits on drops.
void cycle(const Table& h) {
    constexpr int start=3675064;
    int x=start, ticks=0, drops=0;
    for (char ch : "001011001001100130010110100111100110011001100001101001301") {
        if (!ch) break;
        int b=ch-'0', y;
        if ((x&3)==2) {
            ++drops;
            y=x/4+b*(N/4);
            check(h[x]==h[y]-17);
        } else {
            ++ticks;
            y=(tick(x,0)%(N/2))+b*(N/2);
            check(y==tick(x,0) || y==tick(x,1));
            check(h[x]==2+h[y]);
        }
        x=y;
    }
    check(x==start && ticks==51 && drops==6);
    std::printf("critical walk %d ticks, %d drops\n",ticks,drops);
}

// All 2^11 possible initial words for the first pair through tick 9.
void short_bound() {
    int worst=0;
    for (int x=0;x<2048;++x) {
        int y=x,t=0;
        while ((y&3)!=2) {
            check(++t<=9);
            y=tick(y,0);
        }
        worst=std::max(worst,t);
    }
    check(worst==9);
}

int budget(int j) { return std::min(7*j+2,(13*j+10)/2); }
// A suffix s lists the bits strictly after the earliest known white
// through the nominated white, inclusive. The inputs used to reach
// the nomination are 0 followed by s minus its final bit, or empty
// for an empty suffix.
using Word=std::vector<int>;
bool covered(int w, const Word& suffix) {
    if (!w) return false;
    int d=static_cast<int>(suffix.size());
    if (d<2*w) return true;
    // For t<w use the entire length-w stripe as initial data. The real
    // histories agree with this reference inside the growing triangle.
    check(w<=126);
    __uint128_t mask=(__uint128_t(1)<<w)-1, x=(mask/3)*2;
    for (int t=0;t<d;++t) {
        int c=t ? suffix[t-1] : 0;
        if (t>=w && (x>>(w-1))==0) {
            if (!--w) return false;
            mask>>=1;
        }
        x=((2*x+c)^(x|(x>>1)))&mask;
    }
    return true;
}

constexpr int cells=12, sizeS=1<<cells;
using Pre=std::array<unsigned char,sizeS>;
int nextS[2][2][sizeS];
void fill_strip() {
    for (int x=0;x<sizeS;++x)
        for (int c=0;c<2;++c)
            for (int b=0;b<2;++b)
                nextS[c][b][x]=((2*x+c)^(x|(x>>1)|(b<<(cells-1))))&(sizeS-1);
}
// Each entry is a bit mask of possible final low bits starting here.
int prepend(Pre& out, const Pre& in, int c) {
    int possible=0;
    for (int x=0;x<sizeS;++x) {
        out[x]=in[nextS[c][0][x]] | in[nextS[c][1][x]];
        possible|=out[x];
    }
    return possible;
}

// Direct checks on small light cones. Compute every site separately.
int scalar_tick(int x, int c) {
    int y=0;
    for (int i=0;i<cells;++i) {
        int l=i==0 ? c : (x>>(i-1))&1;
        y|=(l^int(((x>>i)&3)!=0))<<i;
    }
    return y;
}
void controls() {
    int after8=0;
    for (int x=0;x<sizeS;++x) {
        int v=x;
        for (int t=0;t<8;++t) v=scalar_tick(v,1);
        after8|=1<<(v&1);
        check((scalar_tick(v,1)&3)==2);
        for (int b=0;b<2;++b)
            for (int c=0;c<2;++c)
                check(nextS[c][b][x]==scalar_tick(x+(b<<cells),c));
    }
    check(after8==3);
    // Compare the backward two-color test to all initial cones on words
    // of at most eight ticks. The last unknown is outside the light cone.
    for (int d=0;d<=8;++d) for (int word=0;word<(1<<d);++word) {
        Pre set, tmp;
        for (int x=0;x<sizeS;++x) set[x]=1<<(x&1);
        for (int i=d-1;i>=0;--i) {
            prepend(tmp,set,(word>>i)&1);
            set=tmp;
        }
        for (int x=0;x<(1<<(d+1));++x) {
            int v=x;
            for (int i=0;i<d;++i) v=scalar_tick(v,(word>>i)&1);
            check(set[x]==(1<<(v&1)));
        }
    }
    // Simulate the known prefix on lists, retaining its last site exactly
    // when black. Exercise all white-ending gap suffixes through length 12.
    for (int d=1;d<=12;++d) for (int word=0;word<(1<<(d-1));++word) {
        Word s(d);
        for (int i=0;i<d;++i) s[i]=(word>>i)&1;
        for (int w=2;w<=8;w+=2) {
            Word a;
            for (int i=0;i<w;++i) a.push_back(i%2);
            for (int t=0;t<d && !a.empty();++t) {
                Word b;
                for (int i=0;i<int(a.size());++i) {
                    if (i+1==int(a.size()) && !a[i]) break;
                    int l=i ? a[i-1] : (t ? s[t-1] : 0);
                    b.push_back(l^int(a[i] || a[i+1]));
                }
                a=b;
            }
            check(covered(w,s)==!a.empty());
        }
    }
}

constexpr int K=6;
int largest[K+1], open_limit[K+1];
long long survivors[K+1];
Word witness[K+1];
void branch(const Word& s, const Pre& pre, int depth) {
    ++survivors[depth];
    if (int(s.size())>largest[depth]) {
        largest[depth]=int(s.size());
        witness[depth]=s;
    }
    if (depth==K) return;
    int j=1;
    while (!covered(2*j,s)) ++j;
    check(j<=int(s.size())/4+1);
    if (depth==K-1 && largest[K]>=int(s.size())+budget(j)) return;
    Pre black=pre, next, white;
    for (int r=0; r<budget(j); ++r) {
        // No assumption on the tick before the black run. If the
        // current table had forced the answer, the loop would have
        // stopped on the previous iteration. At r=0 the parent passed.
        open_limit[depth+1]=std::max(open_limit[depth+1],int(s.size())+r+1);
        if (prepend(white,black,0)==3) {
            Word v(r,1);
            v.push_back(0);
            v.insert(v.end(),s.begin(),s.end());
            branch(v,white,depth+1);
        }
        if (prepend(next,black,1)!=3) break;
        black=next;
    }
}
void spans() {
    fill_strip();
    controls();
    Pre pre;
    for (int x=0;x<sizeS;++x) pre[x]=1<<(x&1);
    branch({},pre,0);
    constexpr int expected[]={0,9,23,48,106,202,350};
    for (int i=0;i<=K;++i) check(largest[i]==expected[i] && open_limit[i]==expected[i]);
    for (int i=1;i<=K;++i) {
        std::printf("whites %d  visited %lld  span %d  open %d  gaps",
                    i,survivors[i],largest[i],open_limit[i]);
        int d=0;
        for (int c:witness[i]) {
            ++d;
            if (!c) { std::printf(" %d",d); d=0; }
        }
        std::puts("");
    }
}

int main() {
    short_bound();
    auto h=potential();
    verify(h);
    cycle(h);
    spans();
}
