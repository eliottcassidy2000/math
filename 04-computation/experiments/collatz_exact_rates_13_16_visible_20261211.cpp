// Replay: c++ -O3 -std=c++17 collatz_exact_rates_13_16_visible_20261211.cpp -o /tmp/scan && /tmp/scan 12 && /tmp/scan 14 && /tmp/scan 15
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

 const int p=2*(d-5)+1, q=d-5;


 if(d!=12&&d!=14&&d!=15){cerr<<"use 12, 14 or 15\n";return 2;}
 const int first=d==12?480:d==14?151:141,last=d==12?600:d==14?330:240;
 const int den=d==12?104:d==14?91:43,num=d==12?223:d==14?192:90,change=d==12?1:d==14?-1:-3;
 vector<int> a(K),b(K),U(K,1000000000),saved;
 auto F=[&](const vector<int>& x,vector<int>& y,int cost){
   const auto [lo,hi]=minmax_element(x.begin(),x.end());
   const int w=(*hi-*lo)/cost+5;
   int v=1000000000;
   for(int j=N-w;j<N;++j){int k=take[j];if(k>=0)v=min(v,x[k]);v+=cost;}
   fill(y.begin(),y.end(),-1000000000);
   for(int j=0;j<N;++j){int k=take[j];if(k>=0)v=min(v,x[k]);v+=cost;int &z=y[to[j]];if(v>z)z=v;}
 };
 int intercept=-1000000000;
 for(int n=0;n<=last;n++){
   if(n<first)intercept=max(intercept,den*(*max_element(a.begin(),a.end()))-num*n);
   if(n==first)saved=a;
   if(n>=first)for(int i=0;i<K;i++)U[i]=min(U[i],q*a[i]-p*(n-first));
   if(n<last){F(a,b,1);swap(a,b);}
 }
 if(d==15)for(int j=0;j<90;j++){F(U,b,q);for(int i=0;i<K;i++)U[i]=b[i]-p;}
 vector<int> original=U;
 int shift= -1000000000;
 for(int i=0;i<K;i++)shift=max(shift,q*saved[i]-U[i]);
 for(int j=0;j<=den;j++){
   if(j==den){
      for(int i=0;i<K;i++)if(U[i]!=original[i]+change){cerr<<"identity failed at "<<i<<endl;return 2;}
      break;
   }
   int hval=*max_element(U.begin(),U.end());
   int numerator=den*(shift+hval)+(den*p-q*num)*j-q*num*first;
   int qint=numerator/q-(numerator<0&&numerator%q);
   intercept=max(intercept,qint);
   F(U,b,q);for(int i=0;i<K;i++)U[i]=b[i]-p;
 }
 cout<<"verified d "<<d<<" states "<<K<<" cost shift "<<q*num<<"/"<<q<<" over "<<den<<" strips, exact rate "<<num<<"/"<<den<<", intercept "<<intercept<<endl;
}

