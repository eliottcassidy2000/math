// Unlabeled color-class sizes and integer-convex wedge bounds at order 3250.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <limits>
#include <vector>

using Count=long long;
constexpr int n=3250,d=57;
constexpr Count inf=std::numeric_limits<Count>::max()/4;
Count pairs(Count x) {return x*(x-1)/2;}
Count collide(Count items,Count bins) {
    if(!bins)return items?inf:0;
    Count a=items/bins,r=items%bins;
    return bins*pairs(a)+r*a;
}
int main(){
    // In any independent class, every one of the d*a incident edges must
    // enter a different class, and the other n-a sites have d slots each.
    std::array<Count,n/2+1> floor{};
    for(int a=0;a<=n/2;++a)floor[a]=collide(collide(d*a,n-a),pairs(a));
    std::array<Count,n+1> prev,next;
    prev.fill(inf);prev[0]=0;
    std::array<std::array<int,n+1>,9> last{};
    for(int k=1;k<=8;++k){
        next.fill(inf);
        for(int used=0;used<=n;++used)if(prev[used]!=inf)
            for(int a=0;a<=n/2 && used+a<=n;++a){
                Count value=prev[used]+floor[a];
                if(value<next[used+a]){next[used+a]=value;last[k][used+a]=a;}
            }
        prev=next;
        if(k==1)continue;
        std::cout<<k<<" colors, at least "<<(next[n]+1)/2<<" squares, relaxation sizes";
        int used=n;
        for(int t=k;t>=1;--t){int a=last[t][used];std::cout<<' '<<a;used-=a;}
        std::cout<<'\n';
    }
    for(auto [sites,k]:std::vector<std::pair<int,int>>{{2,1},{5,2},{10,3},{50,7}}) {
        Count size=n/sites,D=sites*pairs(size),A=Count(sites)*k/2*size*size;
        Count N=pairs(n)-D-A,W=n*pairs(d),L=n*collide(d,k);
        Count minimum=inf;
        // W-L is the complementary total; each wedge belongs to one type.
        // The convex objective is minimized at its lower endpoint here.
        for(Count S=L;S<=W;++S)
            minimum=std::min(minimum,collide(S,D)+collide(W-S,N));
        std::cout<<sites<<" uniformly sized fibers: at least "<<(minimum+1)/2<<" squares\n";
    }
}
