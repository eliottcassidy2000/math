#include <bits/stdc++.h>
#include <omp.h>
using namespace std;using U=uint64_t;
int main(int argc,char**argv){
 if(argc!=2)return 2;
 U n=stoull(argv[1]),words=(n>>6)+1;
 vector<U> a={0};
 for(U i=1;;i++){U t=i*(i+1)*(i+2)/6;if(t>n)break;a.push_back(t);}
 vector<U> pairs;
 for(U x:a)for(U y:a){if(y>x || x+y>n)break;pairs.push_back(x+y);}
 sort(pairs.begin(),pairs.end());pairs.erase(unique(pairs.begin(),pairs.end()),pairs.end());
 vector<U> V(words);
 // Intersect every sorted pair-sum list translated by a third term with
 // the destination block. All writes in a block belong to one thread.
 const U blk=1<<17; // words
 #pragma omp parallel for schedule(dynamic,1)
 for(U lo=0;lo<words;lo+=blk){
  U hi=min(lo+blk,words), minv=64*lo,maxv=min(n,64*hi-1);
  for(U x:a){
   if(x>maxv)break;
   auto p=lower_bound(pairs.begin(),pairs.end(),x<minv?minv-x:0),q=upper_bound(p,pairs.end(),maxv-x);
   for(;p!=q;p++){U t=*p+x; V[t>>6]|=U(1)<<(t&63);}
  }
 }
 U hits3=0;
 #pragma omp parallel for reduction(+:hits3)
 for(U i=0;i<words;i++)hits3+=__builtin_popcountll(V[i]);
 cout<<"t "<<n<<" 3 "<<n+1-hits3<<endl;
 vector<vector<U>> misses((words+blk-1)/blk);
 #pragma omp parallel for schedule(dynamic,1)
 for(U lo=0;lo<words;lo+=blk){
  U hi=min(lo+blk,words);
  auto& E=misses[lo/blk];
  for(U i=lo;i<hi;i++){
   U h=V[i],want=~U(0);
   if(i==words-1&&(n&63)!=63)want=(U(1)<<((n&63)+1))-1;
   for(size_t k=1;k<a.size()&&h!=want;k++){
    U x=a[k],w=x>>6,b=x&63;
    if(w>i)break;
    U j=i-w; h|=b?(V[j]<<b)|(j?V[j-1]>>(64-b):0):V[j];h&=want;
   }
   U z=want&~h;
   while(z){unsigned b=__builtin_ctzll(z);z&=z-1;E.push_back(64*i+b);}
  }
 }
 U count=0,last=0;for(auto&e:misses)if(!e.empty()){count+=e.size();last=e.back();}
 cout<<"t "<<n<<" 4 "<<count<<" "<<last<<"\n";
 for(auto&e:misses)for(U x:e)cout<<x<<"\n";
}
