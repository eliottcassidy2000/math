#include <bits/stdc++.h>
using namespace std;
int main(){for(int P=1;P<=11;P++){unsigned S=1u<<P,M=S-1;vector<int> cs(S,-1);for(unsigned r=0;r<S;r++)if(!(__builtin_popcount(r)&1)){unsigned u=r;for(int k=1;k<P;k<<=1)u^=u<<k;cs[r]=(u<<1)&M;}
uint64_t all=(uint64_t)S*S;vector<unsigned char> old(all,1),cur(all);uint64_t internal=0;for(unsigned a=0;a<S;a++)for(unsigned b=0;b<S;b++)internal+=cs[a|b]>=0;cout<<"P "<<P<<" internal "<<internal;
for(int h=1;h<=8;h++){uint64_t survive=0;for(unsigned a=0;a<S;a++)for(unsigned b=0;b<S;b++){int c=cs[a|b];uint64_t id=(uint64_t)a*S+b;cur[id]=c>=0&&(old[(uint64_t)b*S+c]||old[(uint64_t)b*S+(c^M)]);}
for(unsigned a=0;a<S;a++)for(unsigned b=0;b<S;b++){int c=cs[a|b];if(c>=0)survive+=cur[(uint64_t)b*S+c]+cur[(uint64_t)b*S+(c^M)];}
cout<<" "<<survive;swap(cur,old);}
cout<<endl;}}
