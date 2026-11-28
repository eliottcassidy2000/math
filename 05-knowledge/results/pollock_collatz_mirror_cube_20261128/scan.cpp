#include <cstdio>
#include <cstdint>
#include <unordered_map>
#include <vector>
using I=int64_t;
struct P{I c,r;};
I f(I x){return (x*x*x-x)/6;}
I H(I c,I d,I z){return 1+2*(f(c-1)+2*f(c+1-d)+f(c+1+2*d)+f(z));}
std::unordered_map<I,std::vector<P>> targets;
I maxv;int hits=0;
void dfs(I v,I q){
 if(v>maxv)return;
 I h=1662*v-58*q+427;
 auto it=targets.find(h);
 if(it!=targets.end()) for(auto [c,r]:it->second){printf("c=%ld r=%ld v=%ld H=%ld\n",c,r,v,h);++hits;}
 dfs(2*v,q);dfs(2*v+1,q+(v+1)/2);
}
int main(){
 const I bound=H(6500,3,8);
 I rows=0;
 for(I r=3;;r+=2){
   I d=(r*r-3)/2,z=d*r-1;
   if(H(2*d+2,d,z)>bound)break;
   for(I c=2*d+2;H(c,d,z)<=bound;++c){targets[H(c,d,z)].push_back({c,r});++rows;}
 }
 maxv=(bound-427)/1604;
 dfs(10,1);
 printf("%d matches; %ld parameter pairs; max payload=%ld; max lower count=%ld\n",hits,rows,maxv,bound);
}
