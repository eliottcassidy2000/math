
#include <cstdio>
#include <cstdint>
#include <algorithm>
#include <vector>
#include <string>
#include <cstdlib>
struct U{
 uint64_t w[4];
 U(uint64_t a=0):w{a,0,0,0}{}
 explicit operator uint64_t()const{return w[0];}
 bool operator==(const U&o)const{return w[0]==o.w[0]&&w[1]==o.w[1]&&w[2]==o.w[2]&&w[3]==o.w[3];}
 bool operator!=(const U&o)const{return !(*this==o);}
 U op(const U&o,int t)const{U a;for(int i=0;i<4;i++)a.w[i]=t==0?w[i]&o.w[i]:t==1?w[i]|o.w[i]:w[i]^o.w[i];return a;}
 U operator&(const U&o)const{return op(o,0);} U operator|(const U&o)const{return op(o,1);} U operator^(const U&o)const{return op(o,2);}
 U operator~()const{U a;for(int i=0;i<4;i++)a.w[i]=~w[i];return a;}
 U operator>>(int k)const{U a;int q=k>>6,r=k&63;for(int i=0;i<4&&i+q<4;i++){a.w[i]=w[i+q]>>r;if(r&&i+q+1<4)a.w[i]|=w[i+q+1]<<(64-r);}return a;}
 U operator<<(int k)const{U a;int q=k>>6,r=k&63;for(int i=q;i<4;i++){a.w[i]=w[i-q]<<r;if(r&&i>q)a.w[i]|=w[i-q-1]>>(64-r);}return a;}
 U operator-(uint64_t x)const{U a=*this;for(int i=0;i<4&&x;i++){uint64_t y=a.w[i];a.w[i]-=x;x=(y<x);}return a;}
 U& operator^=(const U&o){return *this=*this^o;} U& operator|=(const U&o){return *this=*this|o;}
 U& operator<<=(int k){return *this=*this<<k;} U& operator>>=(int k){return *this=*this>>k;}
};
constexpr int P=256;
struct Node {U a,b; uint32_t son[2]; uint8_t rot[2], seen; bool sink;};
static uint64_t mix(uint64_t x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);}
static uint64_t hash(U a,U b){uint64_t x=0;for(int i=0;i<4;i++){x=mix(x^static_cast<uint64_t>(a));a>>=64;x=mix(x^static_cast<uint64_t>(b));b>>=64;}return x;}
U rot(U x,int t){return t?((x>>t)|(x<<(P-t))):x;}
int low(U m){for(int j=0;j<4;j++,m>>=64){uint64_t q=static_cast<uint64_t>(m);if(q)return 64*j+__builtin_ctzll(q);}abort();}
int can(U &a,U &b){U poss=~U(0);for(const U& x:{a,b})for(int i=0;i<P && (poss&(poss-1))!=0;i++){U z=poss&~rot(x,i);if(z!=0)poss=z;}int k=low(poss);a=rot(a,k);b=rot(b,k);return k;}
const uint32_t NIL=~uint32_t(0);
std::vector<Node> A;
std::vector<uint32_t> index(1<<19,NIL);
uint32_t locate(const U &a,const U &b){uint32_t k=hash(a,b)&(index.size()-1);while(index[k]!=NIL){auto &x=A[index[k]];if(a==x.a&&b==x.b)break;k=(k+1)&(index.size()-1);}return k;}
void grow(){index.assign(index.size()*2,NIL);for(uint32_t k=0;k<A.size();k++)index[locate(A[k].a,A[k].b)]=k;}
uint32_t add(U a,U b){uint32_t k=locate(a,b);if(index[k]!=NIL)return index[k];if(A.size()*10>=index.size()*7){grow();k=locate(a,b);}uint32_t j=A.size();index[k]=j;A.push_back({a,b,{NIL,NIL},{0,0},0,false});return j;}
void prepare(uint32_t u){U a=A[u].a,b=A[u].b,c=a|b;for(int t=1;t<P;t*=2)c^=c<<t;
 if(((c>>(P-1))&1)!=0){A[u].sink=true;return;}
 c<<=1;for(int f=0;f<2;f++){U x=b,y=f?~c:c;int r=can(x,y);auto v=add(x,y);A[u].son[f]=v;A[u].rot[f]=r;}
}
struct Frame {uint32_t u; uint8_t next,phase,from;};
int main(int argc,char**argv){
 uint32_t cap=argc>1?strtoul(argv[1],0,10):4000000; uint64_t seed=argc>2?strtoull(argv[2],0,10):0;
 U a=0,b=0;for(int i=0;i<P;i+=4){a|=U(10)<<i;b|=U(12)<<i;}
 auto phase=can(a,b);add(a,b);std::vector<Frame> S{{0,0,uint8_t(phase),0}},winner;
 uint64_t done=0;uint64_t nextreport=1000000;
 while(!S.empty()&&A.size()<=cap){
  auto &t=S.back();uint32_t u=t.u;
  if(!A[u].seen){A[u].seen=1;prepare(u);if(A[u].sink&&S.size()>winner.size())winner=S;}
  if(A[u].sink||t.next==2){A[u].seen=2;S.pop_back();done++;continue;}
  uint8_t f=t.next++ ^ (seed?(mix(hash(A[u].a,A[u].b)^seed)&1):0);uint32_t v=A[u].son[f];uint8_t o=t.phase+A[u].rot[f];
  if(A[v].seen==1){printf("cycle reached at depth %zu\n",S.size());S.push_back({v,0,o,f});winner=S;break;}
  if(!A[v].seen)S.push_back({v,0,o,f});
  if(A.size()>=nextreport){fprintf(stderr,"nodes=%zu done=%llu stack=%zu best=%zu\n",A.size(),(unsigned long long)done,S.size(),winner.size());nextreport+=1000000;}
 }
 printf("nodes=%zu done=%llu open=%zu witness_depth=%zu\n",A.size(),(unsigned long long)done,S.size(),winner.empty()?0:winner.size()-1);
 printf("word=1000");for(size_t j=1;j<winner.size();j++){auto t=winner[j];printf("%d",int(uint64_t((A[t.u].b>>((P-t.phase)%P))&1)));}puts("");
}