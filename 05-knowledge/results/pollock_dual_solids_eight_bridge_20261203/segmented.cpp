#include <bits/stdc++.h>
#include <omp.h>
using namespace std;using U=uint64_t;
int main(int argc,char**argv){
 if(argc!=4)return 2;
 U lower=stoull(argv[1]),upper=stoull(argv[2]),maxshift=stoull(argv[3]);
 if(lower%64 || lower>upper)return 2;
 vector<U> a={0};for(U i=1;;i++){U t=i*(i+1)*(i+2)/6;if(t>upper)break;a.push_back(t);}
 if(maxshift>=a.size())return 2;
 vector<U> pairs;for(U x:a)for(U y:a){if(y>x || x+y>upper)break;pairs.push_back(x+y);}
 sort(pairs.begin(),pairs.end());pairs.erase(unique(pairs.begin(),pairs.end()),pairs.end());
 U src=(a[maxshift]>>6)+1;
 const U block=1<<22,tile=1<<16; // words
 U count=(upper/64-lower/64)/block+1;
 vector<vector<U>> misses(count);
 #pragma omp parallel for schedule(dynamic,1)
 for(U b=0;b<count;b++){
  U lo=lower/64+b*block,hi=min(lo+block,upper/64+1),l=lo>src?lo-src:0;
  vector<U> V(hi-l);
  for(U p=l;p<hi;p+=tile){
   U x0=p*64,x1=min(upper,64*min(hi,p+tile)-1);
   for(U x:a){
    if(x>x1)break;
    auto begin=lower_bound(pairs.begin(),pairs.end(),x0>x?x0-x:0),end=upper_bound(begin,pairs.end(),x1-x);
    for(;begin!=end;begin++){U t=*begin+x;V[(t>>6)-l]|=U(1)<<(t&63);}
   }
  }
  auto &E=misses[b];
  for(U i=lo;i<hi;i++){
   U want=~U(0);if(i==upper/64&&(upper&63)!=63)want=(U(1)<<((upper&63)+1))-1;
   U h=V[i-l];
   for(U k=1;k<=maxshift&&h!=want;k++){
     U w=a[k]>>6,f=a[k]&63;
     if(w>i)break;
     U j=i-w;h|=f?(V[j-l]<<f)|(j?V[j-1-l]>>(64-f):0):V[j-l];h&=want;
   }
   U miss=want&~h;while(miss){int j=__builtin_ctzll(miss);miss&=miss-1;E.push_back(64*i+j);}
  }
  if((b&127)==0)fprintf(stderr,"block=%llu misses=%zu\n",(unsigned long long)b,E.size());
 }
 U holes=0;for(auto&E:misses)holes+=E.size();
 cout<<lower<<" "<<upper<<" max fourth index "<<maxshift<<" unverified "<<holes<<"\n";
 for(auto&E:misses)for(U x:E)cout<<x<<"\n";
}
