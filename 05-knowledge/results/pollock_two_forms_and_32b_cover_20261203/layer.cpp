
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
using u64=uint64_t;
int main(int ac,char** av){
  if(ac!=4) return 2;
  u64 N=stoull(av[2]); int k=stoi(av[3]), sz=(N>>6)+1;
  vector<u64> D;
  for(long long x=1;;x++){
    long long y=av[1][0]=='t'? x*(x+1)*(x+2)/6:x*(2*x*x+1)/3;
    if(y>N)break;
    D.push_back(y);
  }
  vector<u64> V(sz),W(sz);
  V[0]=1;
  auto set=[&](vector<u64>& X,u64 a){X[a>>6]|=1ULL<<(a&63);};
  auto bit=[&](const vector<u64>& X,u64 a){return X[a>>6]>>(a&63)&1;};
  for(int j=0;j<(int)D.size();++j){set(V,D[j]);for(int l=j;l<(int)D.size()&&D[l]<=N-D[j];++l)set(V,D[j]+D[l]);}
  for(int t=3;t<=k;t++){
    long long hits=0;
    #pragma omp parallel for reduction(+:hits)
    for(int i=0;i<sz;i++)hits+=__builtin_popcountll(V[i]);
    if((long long)N+1-hits<2500000){
      W=V;
      #pragma omp parallel for schedule(dynamic,512)
      for(int i=0;i<sz;i++){
        u64 miss=~V[i],z=0;
        while(miss){int b=__builtin_ctzll(miss); u64 h=64ULL*i+b;miss&=miss-1;
          if(h>N)break;
          for(u64 d:D){if(d>h)break;if(bit(V,h-d)){z|=1ULL<<b;break;}}
        }
        W[i]|=z;
      }
    }else if(t==4 && getenv("WORD4")){
      #pragma omp parallel for schedule(dynamic,16384)
      for(int i=0;i<sz;i++){
        u64 h=V[i];
        for(u64 d:D){
          int w=d>>6,b=d&63;
          if(w>i || h==~0ULL)break;
          int j=i-w;
          h|=b? (V[j]<<b)|(j?V[j-1]>>(64-b):0ULL) : V[j];
        }
        W[i]=h;
      }
    }else{
      W=V;
      #pragma omp parallel
      {
        int p=omp_get_thread_num(),np=omp_get_num_threads();
        int lo=(long long)p*sz/np,hi=(long long)(p+1)*sz/np;
        // Each thread owns its destination words throughout this round.
        for(u64 d:D){
          int w=d>>6,b=d&63,s=max(lo,w);
          if(!b){for(int i=s;i<hi;i++)W[i]|=V[i-w];}
          else{
            if(s==w&&s<hi){W[s]|=V[0]<<b;s++;}
            for(int i=s;i<hi;i++)W[i]|=(V[i-w]<<b)|(V[i-w-1]>>(64-b));
          }
        }
      }
    }
    V.swap(W);
    long long missing=0;u64 last=0;
    for(int i=0;i<sz;i++){
      u64 miss=~V[i];
      if(i==sz-1&&((N&63)!=63))miss&=(1ULL<<((N&63)+1))-1;
      if(miss){missing+=__builtin_popcountll(miss);last=64ULL*i+63-__builtin_clzll(miss);}
    }
    cout<<av[1]<<" "<<N<<" "<<t<<" "<<missing<<" "<<last<<endl;
  }
  for(int i=0;i<sz;i++){u64 z=~V[i];while(z){int b=__builtin_ctzll(z);z&=z-1;u64 h=64ULL*i+b;if(h<=N)cout<<h<<"\n";}}
}
