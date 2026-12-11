// Replay: c++ -O3 -std=c++17 collatz_15_visible_nineteen_ninths_upper_20261211.cpp -o /tmp/scan && /tmp/scan 14 566
// Expected: upperResidual 0 allHorizonIntercept 39; longBand 951 952 over 451 strips.
#include <algorithm>
#include <iostream>
#include <vector>
#include <string>
using namespace std;
int ix(int x){return x-x/3-1;}
int main(int argc,char** argv){
 int d=argc>1?stoi(argv[1]):14, steps=argc>2?stoi(argv[2]):200;
 int M=1;for(int i=0;i<d;++i)M*=3;
 int N=2*M, P=3*M, K=N/3;
 vector<int> to(N),take(N,-1);
 for(int j=0,u=1;j<N;++j){
  if(u%3==1&&((u-1)/3)%3)take[j]=ix((u-1)/3);
  u=(u+(u&1)*P)/2;to[j]=ix(u%M);
 }


 const int p=19,q=9,first=151,last=330;
 vector<int> a(K),b(K),U(K,1000000000),saved,base;
 auto F=[&](const vector<int>& x,vector<int>& y,int c){
   const auto [lo,hi]=minmax_element(x.begin(),x.end());
   const int w=(*hi-*lo)/c+5;
   int v=1000000000;
   for(int j=N-w;j<N;++j){int k=take[j];if(k>=0)v=min(v,x[k]);v+=c;}
   fill(y.begin(),y.end(),-1000000000);
   for(int j=0;j<N;++j){int k=take[j];if(k>=0)v=min(v,x[k]);v+=c;int &z=y[to[j]];if(v>z)z=v;}
 };
 int early=-1000000000;
 for(int n=0;n<=steps;n++){
   if(n<first)early=max(early, q*(*max_element(a.begin(),a.end()))-p*n);
   if(n==115)base=a;
   if(n==first)saved=a;
   if(n>=first&&n<=last)for(int i=0;i<K;i++)U[i]=min(U[i],q*a[i]-p*(n-first));
   if(n==last){
    F(U,b,q);int residual=-1000000000,intercept=-1000000000;
    for(int i=0;i<K;i++){residual=max(residual,b[i]-U[i]-p);intercept=max(intercept,q*saved[i]-U[i]);}
    const int ub=max(early,(*max_element(U.begin(),U.end()))+intercept-p*first);
    cout<<"upperResidual "<<residual<<" allHorizonIntercept "<<ub<<endl;
    if(d==14&&residual>0)return 2;
   }
   if(n==steps){
    int lo=1000000000,hi=-1000000000;for(int i=0;i<K;i++){int w=a[i]-base[i];lo=min(lo,w);hi=max(hi,w);}
    cout<<"longBand "<<lo<<" "<<hi<<" over "<<steps-115<<" strips"<<endl;break;
   }
   F(a,b,1);swap(a,b);
 }
}
