#include <cstdio>
#include <cstdint>
#include <unordered_map>
using I=int64_t;
I f(I x){return (x*x*x-x)/6;}
I H(I c){return 1+2*(f(c-1)+2*f(c-5)+f(c+13)+f(5));}
std::unordered_map<I,I> targets;
I maxv;int hits=0;
void dfs(I v,I q){
 if(v>maxv)return;
 I h=1662*v-58*q+427;
 auto it=targets.find(h);
 if(it!=targets.end()){printf("c=%ld v=%ld H=%ld\n",it->second,v,h);++hits;}
 dfs(2*v,q);dfs(2*v+1,q+(v+1)/2);
}
int main(){const I stop=6500;
 for(I c=14;c<=stop;++c)targets[H(c)]=c;
 maxv=(H(stop)-427)/1604;
 dfs(10,1);
 printf("%d hits; max payload=%ld\n",hits,maxv);
}