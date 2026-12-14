#include <algorithm>
#include <array>
#include <bit>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
#ifndef ORDER
#define ORDER 18
#define DEG 6
#define UPPER 20
#define PREV 41
#define OUTERPREV 17
#endif
constexpr int N=ORDER,A=DEG,BASE=A+1,B=N-BASE,ALL=(1<<N)-1,P=A*(A-1)/2;
int g[N],avail[N],rem[N],lowNeed[N],labels[B],binom[B+1][B+1];
long long nodes=0,charts=0;
vector<int> pairMask;
vector<array<int,P>> perms;
vector<unsigned char> seen(1<<P);
int count(int x){return popcount((unsigned int)x);}
int low(int x){return countr_zero((unsigned int)x);}
void add(int i,int j){g[i]^=1<<j;g[j]^=1<<i;rem[i]--;rem[j]--;lowNeed[i]--;lowNeed[j]--;}
void del(int i,int j){g[i]^=1<<j;g[j]^=1<<i;rem[i]++;rem[j]++;lowNeed[i]++;lowNeed[j]++;}
bool ok(int i,int j){
 if(g[i]&g[j])return false;
 for(int x=g[i];x;x&=x-1)if(count(g[low(x)]&g[j])>=2)return false;
 for(int x=g[j];x;x&=x-1)if(count(g[low(x)]&g[i])>=2)return false;
 return true;
}
bool dfs(int open,int need);
bool pick(int i,int opts,int k,int open,int need){
 if(!k)return dfs(open,need);
 while(count(opts)>=k){
  int j=low(opts);opts&=opts-1;
  if(ok(i,j)){add(i,j);if(pick(i,opts,k-1,open,need))return true;del(i,j);}
 }
 return false;
}
bool dfs(int open,int need){
 nodes++;
 if(!need){for(int i=BASE;i<N;i++)if(lowNeed[i]>0)return false;return true;}
 int live[N]={},cap[N]={},slots=0;
 for(int t=open;t;t&=t-1){
  int i=low(t);
  if(!rem[i])continue;
  for(int m=(avail[i]&open&~g[i]);m;m&=m-1){
   int j=low(m);if(rem[j]&&ok(i,j)) live[i]|=1<<j;
  }
  cap[i]=min(rem[i],count(live[i]));if(cap[i]<lowNeed[i])return false;
  slots+=cap[i];
 }
 if(slots<2*need)return false;
 int best=-1,score=1e9,lo=0,hi=0;
 for(int t=open;t;t&=t-1){
  int i=low(t),p=count(live[i]),l=max({0,2*need-slots+cap[i],lowNeed[i]}),h=min(cap[i],need);
  int sc=0;if(l>h)return false;
  for(int k=l;k<=h;k++)sc+=binom[p][k];
  if(sc<score||(sc==score&&cap[i]>cap[best])) {score=sc;best=i;lo=l;hi=h;}
 }
 for(int k=hi;k>=lo;k--)if(pick(best,live[best],k,open^(1<<best),need-k))return true;
 return false;
}
extern int target;
bool chart(int edges){
 charts++;
 fill(g,g+N,0);fill(rem,rem+N,A);fill(lowNeed,lowNeed+N,target-PREV);fill(avail,avail+N,0);
 for(int j=1;j<=A;j++)add(0,j);
 for(int i=0;i<B;i++)for(int m=labels[i];m;m&=m-1)add(BASE+i,1+low(m));
 for(int i=0;i<BASE;i++)if(lowNeed[i]>0)return false;for(int i=BASE;i<N;i++)lowNeed[i]=max(lowNeed[i],edges-OUTERPREV);
 for(int i=0;i<B;i++)for(int j=i+1;j<B;j++)if(!(labels[i]&labels[j])){avail[BASE+i]|=1<<(BASE+j);avail[BASE+j]|=1<<(BASE+i);}
 return dfs(ALL^((1<<BASE)-1),edges);
}
int target,initial[A],num[A],K,mask0;
vector<array<int,A>> stabilizer;
bool singleton(int i,int S){
 if(i==A){
  if(2*K+S+A+UPPER<target)return false;
  for(auto q:stabilizer){for(int j=0;j<A;j++)if(num[j]!=num[q[j]]){if(num[q[j]]<num[j])return false;break;}}
  fill(labels+K+S,labels+B,0);
  return chart(target-A-(2*K+S));
 }
 for(int j=0;j<=min(B-K-S,A-1-initial[i]);j++){
  num[i]=j; fill(labels+K+S,labels+K+S+j,1<<i);
  if(singleton(i+1,S+j))return true;
 }
 return false;
}
int main(int argc,char**argv){
 target=argc>1?atoi(argv[1]):45;
 for(int i=0;i<A;i++)for(int j=i+1;j<A;j++)pairMask.push_back((1<<i)|(1<<j));
 array<int,A> q; iota(q.begin(),q.end(),0);
 vector<array<int,A>> allperms;
 do{
  array<int,P> v;
  for(int i=0;i<P;i++){int z=0;for(int m=pairMask[i];m;m&=m-1)z|=1<<q[low(m)];v[i]=find(pairMask.begin(),pairMask.end(),z)-pairMask.begin();}
  allperms.push_back(q);perms.push_back(v);
 }while(next_permutation(q.begin(),q.end()));
 for(int i=0;i<=B;i++)for(int j=0;j<=i;j++)binom[i][j]=j==0||j==i?1:binom[i-1][j-1]+binom[i-1][j];
 for(int m=0;m<(1<<P);m++){
  if(seen[m])continue;
  K=count(m);if(K>B||K<target-A-B-UPPER)continue;
  stabilizer.clear();
  for(int j=0;j<(int)perms.size();j++){int w=0;for(int p=m;p;p&=p-1)w|=1<<perms[j][low(p)];seen[w]=1;if(w==m)stabilizer.push_back(allperms[j]);}
  fill(initial,initial+A,0);int k=0;for(int p=m;p;p&=p-1){const int z=pairMask[low(p)];labels[k++]=z;for(int b=z;b;b&=b-1)initial[low(b)]++;}
  if(*max_element(initial,initial+A)>=A)continue;
  if(singleton(0,0)){
   cout<<"witness "<<target<<" charts "<<charts<<" nodes "<<nodes<<"\n";
   for(int j=0;j<N;j++)cout<<g[j]<<" ";cout<<"\n";return 0;
  }
 }
 cout<<"excluded "<<target<<" charts "<<charts<<" nodes "<<nodes<<"\n";
}
