// Exact replay: c++ -O3 -std=c++17 this.cpp -o replay; ./replay 15 326 283
// Mathematical chart: reverse doubling, three lifts per retained state.
#include <cassert>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
int ix(int x){return x-x/3-1;}
int main(int argc,char**argv){
 assert(argc>=3);
 int d=stoi(argv[1]), steps=stoi(argv[2]), M=1;
 assert(d>=2 && d<=16 && steps>=0 && steps<16000);
 if(d==15 && argc>3) assert(steps>=326);
 for(int i=0;i<d;i++)M*=3;
 const int K=2*M/3, N=3*K, P=3*M;
 vector<int> take(K);
 {
 vector<int> ordering(K);
 int u=1;
 for(int j=0;j<K;++j){u=(u+(u&1)*P)/2;ordering[ix(u%M)]=j;}
 u=1; int f=0;
 for(int j=0;j<N;++j){if(j%6==2||j%6==4)take[f++]=ordering[ix((u-1)/3)];u=(u+(u&1)*P)/2;}
 }
 vector<uint16_t>A(K),B(K);
 map<int,vector<uint16_t>> old;
 map<uint64_t,pair<int,int>> primes;
 int up=-10000000, plateau=0;
 vector<int> U,L;
 if(d==15 && argc>3){U.assign(K,1000000000);L.assign(K,-1000000000);}
 for(int n=0;n<=steps;n++){
  auto [mn,mx]=minmax_element(A.begin(),A.end());
  up=max(up,43*int(*mx)-90*n);
  if(n%10==0 || n==steps)cout<<n<<" "<<*mn<<" "<<*mx<<endl;
  if(!U.empty()&&n>=283&&n<326){
     plateau=max(plateau,int(*mx)-int(*mn));
     for(int i=0;i<K;++i){int x=43*int(A[i])-90*(n-283);U[i]=min(U[i],x);L[i]=max(L[i],x);}
  }
  if(argc<=3){
   uint64_t h=0xcbf29ce484222325ULL;uint32_t random=1;
   for(int t=0;t<32768;++t){random=random*1664525u+1013904223u; h=(h^(A[random%K]-A[0]+1024))*1099511628211ULL;}
   auto it=primes.find(h);
   if(it!=primes.end()){cout<<"candidate "<<n<<" "<<it->second.first<<" "<<int(A[0])-it->second.second<<endl;return 0;}
   primes[h]={n,A[0]};
  } else {
   for(int k=3;k<argc;++k)if(n==stoi(argv[k]))old.emplace(n,A);
   for(auto&[j,z]:old)if(n==steps||n==j+43){
    int lo=10000000,hi=-10000000;
    for(int k=0;k<K;++k){const int e=int(A[k])-z[k];lo=min(lo,e);hi=max(hi,e);}
    cout<<"compare "<<j<<" "<<n<<" "<<lo<<" "<<hi<<endl;
    if(d==15 && n==326 && j==283) assert(lo==90&&hi==90);
   }
  }
  if(n==steps){
    cout<<"intercept "<<up<<" plateau "<<plateau<<endl;
    if(!U.empty()){
      auto [ul,uh]=minmax_element(U.begin(),U.end());auto [ll,lh]=minmax_element(L.begin(),L.end());
      cout<<"envelopes "<<*ul<<" "<<*uh<<" "<<*ll<<" "<<*lh<<endl;
      vector<int> bestL(K,-1000000000), next(K,-1), costs(K,-1);
      int u=1000000000,l=1000000000, e=-100000000, z=-1;
      const int warm=max(*uh-*ul,*lh-*ll)/43+4;
      for(int j=-warm;j<N;++j){
       const int jj=j<0?N+j:j, rem=jj%6;
       if(rem==2||rem==4){
        int a=take[2*(jj/6)+(rem==4)];
        if(U[a]<u){u=U[a];e=j;z=a;}
        l=min(l,L[a]);
       }
       u+=43;l+=43;
       if(j>=0){
        int y=j%K;
        if(l>bestL[y]){bestL[y]=l;next[y]=z;costs[y]=j-e+1;}
       }
      }
      vector<int> mark(K), dist(K);long long biggest=0;
      int maxdepth=0;map<int,int> cycles;vector<pair<int,int>> root;
      vector<int> stack;
      for(int i=0;i<K;++i)if(!mark[i]){
       const int id=i+1;int v=i;stack.clear();
       while(!mark[v]){mark[v]=id;stack.push_back(v);v=next[v];}
       if(mark[v]==id){
        int len=0,sum=0;
        do{sum+=costs[v];len++;v=next[v];}while(v!=next[stack.back()]);
        if(43LL*sum!=90LL*len){cerr<<"cycle error"<<endl;return 2;}
        cycles[len]++;
        root.push_back({len,v});
        for(int w=len;w>0;--w){int y=stack.back();stack.pop_back();mark[y]=-1;dist[y]=0;}
       }
       while(!stack.empty()){
        int y=stack.back();stack.pop_back();dist[y]=1+dist[next[y]];maxdepth=max(maxdepth,dist[y]);mark[y]=-1;
       }
      }
      cout<<"cycles";
      int maxcycle=0;
      for(auto [len,count]:cycles){cout<<" "<<len<<":"<<count;maxcycle=max(maxcycle,len);}
      cout<<" depth "<<maxdepth<<endl;
      assert(cycles.size()==1 && cycles[86]==1 && maxdepth==160);
      for(auto [len,v]:root){
       cout<<"root "<<len<<" "<<v<<" pattern";
       for(int j=0;j<len;j++){cout<<" "<<costs[v];v=next[v];}
       cout<<endl;
      }
    }
    break;
  }
  const int w=*mx-*mn+4;
  int v=1000000000;
  for(int j=N-w;j<N;j++){
    if(j%6==2)v=min(v,int(A[take[(j/6)*2]]));
    if(j%6==4)v=min(v,int(A[take[(j/6)*2+1]]));
    ++v;
  }
  auto store=[&](int j,int x,bool f){ if(f||x>B[j]) B[j]=x; };
  const int *tk=take.data();
  for(int lane=0;lane<3;lane++){
   const bool f=lane==0;
   for(int j=0;j<K;j+=6){
    store(j,++v,f);store(j+1,++v,f);
    v=min(v,int(A[*tk++]));store(j+2,++v,f);store(j+3,++v,f);
    v=min(v,int(A[*tk++]));store(j+4,++v,f);store(j+5,++v,f);
   }
  }
  swap(A,B);
 }
}
