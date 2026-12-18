#include <array>
#include <algorithm>
#include <cassert>
#include <map>
#include <set>
#include <iostream>
#include <vector>
#include <cstdint>
using namespace std;
using U=unsigned __int128;
int T[64][5],S[65], sigs=0, types=0;
void gen(int mask,vector<int>& row) {
 if(!mask){
   assert(row.size()==5&&types<64);
   copy(row.begin(),row.end(),T[types++]);return;
 }
 int b=mask&-mask;
 for(int s=0;s<sigs;s++)if((S[s]&b)&&(mask&S[s])==S[s]){
   row.push_back(s);gen(mask^S[s],row);row.pop_back();
 }
}
void setup(){
 set<int> orbits; map<int,int> sigindex; int mult[65]={};
 for(int x=1;x<31;x++)for(int y=x+1;y<31;y++){
   auto d=[](int v){return min(v,31-v);};
   int s=(1<<(d(x)-1))|(1<<(d(y)-1))|(1<<(d(y-x)-1));
   if(__builtin_popcount(s)!=3)continue;
   array<int,3> abc={0,x,y};int id=50000;
   for(int a:abc){
     array<int,3> t;
     for(int j=0;j<3;j++)t[j]=(abc[j]-a+31)%31;
     sort(t.begin(),t.end());
     id=min(id,31*t[1]+t[2]);
   }
   if(!orbits.insert(id).second)continue;
   if(!sigindex.count(s)){assert(sigs<65);sigindex[s]=sigs;S[sigs++]=s;}
   mult[sigindex[s]]++;
 }
 assert(orbits.size()==130&&sigs==65);
 for(int m:mult)assert(m==2);
 vector<int> row;gen((1<<15)-1,row);assert(types==64);
 int witness[]={55,38,11,12,40,48,51,54,4,43,32,29,6,3,33,45,58,24,25,13,44,31,2};
 int counts[65]={};
 for(int i:witness)for(int s:T[i])assert(++counts[s]<=2);
 assert(sizeof(witness)/sizeof(*witness)==23);
}
U z[65],t[64],L[15];
long long nodes=0;
int pop(U x){return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64));}
long long hist[66][25]={}; long long packs=0;
long long weightClass[16][66]={};

int clockgrp[15];
long long obstruction[5][2]={};
bool linear3(const int *left,int m,int mod) {
 int a[15][16]={};
 for(int i=0;i<15;i++){for(int j=0;j<m;j++)a[i][j]=left[j]>>i&1;a[i][m]=1;}
 int h=0,k=0;
 while(h<15 && mod>1){
   int i0=-1,j0=-1;
   for(int i=h;i<15&&i0<0;i++)for(int j=k;j<m;j++)if(a[i][j]%3){i0=i;j0=j;break;}
   if(i0<0){
      for(int i=h;i<15;i++){if(a[i][m]%3)return false;for(int j=k;j<=m;j++)a[i][j]/=3;}
      mod/=3;continue;
   }
   for(int j=k;j<=m;j++)swap(a[h][j],a[i0][j]);
   for(int i=h;i<15;i++)swap(a[i][k],a[i][j0]);
   int x=a[h][k],u=1;
   while(x*u%mod!=1)u++;
   for(int j=k;j<=m;j++)a[h][j]=a[h][j]*u%mod;
   for(int i=h+1;i<15;i++){
     int f=a[i][k];
     for(int j=k;j<=m;j++)a[i][j]=(a[i][j]+mod*mod-f*a[h][j])%mod;
   }
   h++;k++;
 }
 return true;
}
void record(U twice){
  int left[15],m=0;
  for(int s=0;s<65;s++)if(!(twice&z[s])){assert(m<15);left[m++]=S[s];}

  bool clock=false;
  for(int orient:{1,2}){
    bool all=true;
    for(int j=0;j<m;j++){
      int C[3]={};
      for(int i=0;i<15;i++)if(left[j]>>i&1)C[clockgrp[i]]++;
      bool ok=false;
      for(int k=0;k<3;k++)if(C[k]==2&&C[(k+orient)%3]==1)ok=true;
      if(!ok){all=false;break;}
    }
    clock|=all;
  }
  const int level=!linear3(left,m,3)?0:!linear3(left,m,9)?1:!linear3(left,m,27)?2:!linear3(left,m,6561)?3:4;
  obstruction[level][clock]++;

}
void solve(U live,U dbl,int r,U uses,int repeated,U twice){
 ++nodes;
 if(!r){int k=pop(uses);hist[k][repeated]++;packs++;record(twice);return;}
 U un=0;
 uint64_t use[65]={};
 for(int i=0;i<64;i++)if((t[i]&live)==t[i]){
   un|=t[i];
   for(int s:T[i])use[s]|=(uint64_t(1)<<i);
 }
 if(pop(un)+pop(un&dbl)<r*5)return;
 int slack[15];
 for(int j=0;j<15;j++){U m=un&L[j];slack[j]=pop(m)+pop(m&dbl)-r;if(slack[j]<0)return;}
 int cut=-1,score=999,low=0,high=0;
 for(int s=0;s<65;s++)if(use[s]){
    int deg=__builtin_popcountll(use[s]),cap=(dbl&z[s])?2:1,smin=100;
    for(int j=0;j<15;j++)if((S[s]>>j)&1)smin=min(smin,slack[j]);
    int lo=max(0,cap-smin),hi=min(cap,r);
    int combos=1+deg+(hi==2?deg*(deg+1)/2:0)-(lo>=1?1:0)-(lo==2?deg:0);
    if(combos<score){score=combos;cut=s;low=lo;high=hi;}
 }
 if(cut<0)return;
 live&=un;dbl&=un;
 U m=z[cut];uint64_t ch=use[cut];
 for(int k=high;k>=low;k--){
   if(!k){solve(live&~m,dbl&~m,r,uses,repeated,twice);continue;}
   for(uint64_t bb=ch;bb;bb&=bb-1){
    int i=__builtin_ctzll(bb);
    U li=live&~(t[i]&~dbl),di=dbl&~t[i];
    if(k==1){solve(li&~m,di&~m,r-1,uses|t[i],repeated,twice|(uses&t[i]));continue;}
    for(uint64_t cc=bb;cc;cc&=cc-1){
      int j=__builtin_ctzll(cc);
      if((li&t[j])!=t[j])continue;
      solve(li&~(t[j]&~di)&~m,di&~t[j]&~m,r-2,uses|t[i]|t[j],repeated+(i==j),twice|(uses&(t[i]|t[j]))|(t[i]&t[j]));
    }
   }
 }
 return;
}
int main(){setup();fill(clockgrp,clockgrp+15,-1);for(int i=1,k=0;i<=15;i++)if(clockgrp[i-1]<0){int j=i;do{clockgrp[j-1]=k;int v=2*j%31;j=min(v,31-v);}while(j!=i);k++;}for(int s=0;s<65;s++){z[s]=U(1)<<s;for(int j=0;j<15;j++)if(S[s]>>j&1)L[j]|=z[s];}
for(int i=0;i<64;i++)for(int s:T[i])t[i]|=z[s];
U u=(U(1)<<65)-1;
solve(u,u,23,0,0,0);
cout<<"nodes "<<nodes<<" types "<<packs<<"\n";
for(int j=0;j<5;j++)cout<<j<<" "<<obstruction[j][0]<<" "<<obstruction[j][1]<<"\n";
}
