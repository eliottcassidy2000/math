#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
long long T(long long n){return n*(n+1)*(n+2)/6;}
int main(int argc,char**argv){
 int cap=argc>1?atoi(argv[1]):1000000;
 assert(cap>0 && cap<=10000000);
 int emax=argc>2?atoi(argv[2]):2;
 assert(emax>=0);
 vector<int> tet;
 for(int t=0;T(t)<=cap;++t)tet.push_back(T(t));
 vector<unsigned char> seen(cap+1);
 for(int e=0;e<=emax;++e){
  for(int n=0;2*T(n)+2*T(n+e)<=cap;++n){
   int m=n+e;
   long long base=2*T(n)+2*T(m);
   vector<int> items;
   for(int a=0;a<=n;++a)for(int b=0;b<=m;++b){
    long long h=base+1LL*(n+1)*a*a+1LL*(m+1)*b*b;
    if(h<=cap)items.push_back(h);
   }
   sort(items.begin(),items.end());
   items.erase(unique(items.begin(),items.end()),items.end());
   for(int h:items) for(int t:tet){
     if(h+t>cap)break;
     seen[h+t]=1;
   }
  }
  int num=accumulate(seen.begin()+1,seen.end(),0);
  if(cap==10000000&&e<=2) {const int truth[]={9998747,9999985,10000000};assert(num==truth[e]);}
  cout<<"gaps 0.."<<e<<" covered "<<num<<" of "<<cap<<"; first missing";
  int missing=0;
  for(int i=1;i<=cap&&missing<(e==1?20:8);++i)if(!seen[i]){cout<<' '<<i;++missing;}
  cout<<"\n";
 }
}
