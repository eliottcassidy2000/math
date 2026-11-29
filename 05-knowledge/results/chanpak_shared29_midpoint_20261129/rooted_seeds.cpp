// Enumerate common labelled two-vertex extensions of the physical 50/58 arc.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
using Rows = std::array<int,8>;
using State = std::array<int,4>;
struct Counts { int ends[256][8]{}; int sums[256]{}; };

Counts count(const Rows &in, int n) {
    Counts c; c.sums[0]=1;
    for(int s=1;s<(1<<n);++s) {
        for(int j=0;j<n;++j) if(s&(1<<j)) {
            int r=s^(1<<j), a=0;
            if(!r) a=1;
            for(int b=r&in[j];b;b&=b-1) a+=c.ends[r][__builtin_ctz(b)];
            c.ends[s][j]=a; c.sums[s]+=a;
        }
    }
    return c;
}
std::array<State,8> profiles(const Rows &rows,int n) {
    int full=(1<<n)-1;
    Rows in{}; for(int i=0;i<n;++i) in[i]=full^rows[i]^(1<<i);
    Counts end=count(in,n), start=count(rows,n);
    std::array<State,8> out{};
    for(int j=0;j<n;++j) {
        int u=0;
        for(int s=0;s<=full;++s) u+=start.ends[s][j]*end.sums[full^s];
        out[j]={end.sums[full],end.ends[full][j],u,end.sums[full^(1<<j)]};
    }
    return out;
}
Rows extend(Rows rows,int n,int mask) {
    for(int i=0;i<n;++i) if(!(mask&(1<<i))) rows[i]|=1<<n;
    rows[n]=mask; return rows;
}
int main() {
    Rows a{46,12,56,48,35,2}, b{46,12,56,16,35,10};
    auto inspect = [&](const Rows &x,const Rows &y,int n,int u,int v) {
        auto A=profiles(x,n), B=profiles(y,n);
        for(int j=0;j<n;++j) {
            auto p=A[j],q=B[j];
            if(p[3]!=q[3]) continue;
            // One P erases the end register without altering the height.
            if(p[2]!=q[2] || std::abs(p[0]-q[0])!=2) continue;
            std::cout<<n<<" "<<u<<" "<<v<<" "<<j;
            for(int k:p) std::cout<<" "<<k;
            for(int k:q) std::cout<<" "<<k;
            std::cout<<"\n";
        }
    };
    inspect(a,b,6,-1,-1);
    for(int u=0;u<64;++u) {
        Rows x=extend(a,6,u),y=extend(b,6,u);
        inspect(x,y,7,u,-1);
        for(int v=0;v<128;++v)
            inspect(extend(x,7,v),extend(y,7,v),8,u,v);
    }
}
