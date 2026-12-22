#include <algorithm>
#include <vector>
#include <iostream>
#include <cstdlib>
#include <cassert>
using namespace std;
inline int md(int a,int b,int y){return max((a^y)&1,max(a-y,y-b));}
inline int xd(int a,int b,int y){return max(b-y,y-a);}
inline pair<int,int> tri(int a,int b,int c,int d,int e,int f){int U=max(max(xd(a,b,c)-md(e,f,c),xd(e,f,c)-md(a,b,c)),max(xd(a,b,d)-md(e,f,d),xd(e,f,d)-md(a,b,d))); int S=a+e,T=b+f,y0=2*c,y1=2*d;int v=y0+4*max(0,(S-y0+3)/4);int L2;if(v<=min(T,y1))L2=S&1;else{int q=min(y1,max(y0,v-4)),w=min(y1,max(y0,v));L2=min(md(S,T,q),md(S,T,w));}return {min(max((a^e)&1,max(a-f,e-b)),L2),U};}
int main(int argc,char**argv){
 int m=argc>1?atoi(argv[1]):128, only=argc>2?atoi(argv[2]):0;
 const int N=1<<20,M=16290089,R=120,cut=131;
 vector<unsigned short> f(M+1);vector<int> p,c,E(N+1),L(N+1);
 for(int q=3;q*q<=M;q+=2)if(!f[q])for(int x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;
 for(int x=3;x<=M;x+=2){if(!f[x])p.push_back(x);if(!f[x]||f[x]>cut)c.push_back(x);}
 assert(p[N]==M);
 for(int k=1,j=0;k<=N;k++){do{j++;}while((c[j]^p[k])&2);E[k]=j;}
 for(int k=N-1,j=L[N]=c.size()-1;k>=0;k--){do{j--;}while((c[j]^p[k])&2);L[k]=j;}
 auto h=[&](int i){return (c[L[i]]-c[E[i-1]])/2;};
 auto cmp=[&](int i,int j){long long a=1LL*h(i)*j,b=1LL*h(j)*i;return a!=b?a>b:i<j;};
 vector<int>A;for(int a=0;a<N-2;a+=6000){vector<int> z;for(int i=max(1,a);i<min(N-2,a+6000);i++)if(10LL*h(i)>3LL*i)z.push_back(i);sort(z.begin(),z.end(),cmp);for(int k=0;k<min(8,(int)z.size());k++)if(z[k]>100)A.push_back(z[k]);}
 sort(A.begin(),A.end(),cmp);A.resize(64);
 int n=*max_element(A.begin(),A.end())-1;vector<int> row(n);for(int j=0;j<n;j++)row[j]=(c[E[j+1]]-c[E[j]])/2;
 int cap=*max_element(row.begin(),row.end()),wall=1;for(int r=0;r<R;r++){wall=abs(wall-2*row[0]);assert(wall==1);for(int j=0;j<n-r-1;j++)row[j]=abs(row[j]-row[j+1]);}
 assert(cap==63&&*max_element(row.begin(),row.begin()+n-R)<=1);
 vector<int> maxu(m),fail(m); int best=m+1; vector<int> br;
 for(int i:A){if(only&&i!=only)continue;assert(i+m-1<=N);
  int k=i-1,n2=1;while(n2<k)n2*=2;vector<unsigned char>z(n2);
  for(int j=0;j<k;j++)z[j]=((c[E[k-j]]-c[E[k-j-1]])>>1)&1;
  for(int d=1;d<n2;d*=2)for(int j=0;j<n2;j+=2*d)for(int u=0;u<d;u++)z[j+d+u]^=z[j+u];
  vector<int>lo(m),u(m),dr(R),dr2(R),dr3(R),tail(R+2),prevlo(m),prevhi(m),prev2lo(m),prev2hi(m),oldlo(m),oldhi(m); int mode=argc<=3?2:atoi(argv[3]);long long checks=0,improve=0;
  for(int j=0;j<m;j++){
    const int p0=((p[i+j]-p[i+j-1])/2)&1;
    lo[j]=p0?1:2;
    u[j]=h(i+j); assert((u[j]&1)==p0 && lo[j]<=u[j]);
  }
  for(int j=0;j<R+2;j++)tail[j]=(c[E[k-R-2+j+1]]-c[E[k-R-2+j]])/2;
  for(int r=0;r<R;r++){dr[r]=tail[R+1-r];dr2[r]=tail[R-r];dr3[r]=tail[R-1-r];for(int j=0;j<R+1-r;j++)tail[j]=abs(tail[j]-tail[j+1]);}
  auto drv=[&](int r,int a){if(r<R)return a==1?dr[r]:a==2?dr2[r]:dr3[r];if(a==1)return (int)z[r];if(a==2)return (int)(z[r]^z[r+1]);return (int)(z[r]^z[r+2]);};
  int first=m+1;
  for(int r=0;r<k+m;r++){ bool binary=true; for(int j=m-1;j>=max(0,r-k);j--){
    if(r==k+j){
      maxu[j]=max(maxu[j],u[j]);if(u[j]>1){fail[j]++;first=min(first,j+1);}
      continue;
    }
    int d=j?0:(r<R?dr[r]:z[r]);
    int l=j?lo[j-1]:d, v=j?u[j-1]:d;
    int diff=(lo[j]^l)&1;
    int L=max(diff,max(lo[j]-v,l-u[j]));
    int U=max(u[j]-l,v-lo[j]);
    if(mode==0 && r>=1 && j>=2) U=min(U,max(prevhi[j]-prevlo[j-2],prevhi[j-2]-prevlo[j]));
    if(mode>=1 && r>=1 && U>1){ auto get=[&](int p,bool upper){return p>=0?(upper?prevhi[p]:prevlo[p]):drv(r-1,-p);};auto [a,b]=tri(get(j,0),get(j,1),get(j-1,0),get(j-1,1),get(j-2,0),get(j-2,1));L=max(L,a);U=min(U,b);}
    if(mode>=2 && r>=2 && U>1){auto get=[&](int p,bool upper){return p>=0?(upper?prev2hi[p]:prev2lo[p]):drv(r-2,-p);};int a=get(j,0),b=get(j,1),c=get(j-1,0),d=get(j-1,1),e=get(j-2,0),f=get(j-2,1),g=get(j-3,0),h=get(j-3,1);long long prod=1LL*((b-a)/2+1)*((d-c)/2+1);if(prod<=256)prod*=((f-e)/2+1);if(prod<=256)prod*=((h-g)/2+1);if(prod<=256){checks++;int V=0;for(int w=a;w<=b;w+=2)for(int x=c;x<=d;x+=2)for(int y=e;y<=f;y+=2)for(int z=g;z<=h;z+=2){int A=abs(w-x),B=abs(x-y),C=abs(y-z);V=max(V,abs(abs(A-B)-abs(B-C)));}if(V<U){improve++;U=V;}}}
    assert(L<=U); oldlo[j]=L;oldhi[j]=U; if(U>1) binary=false;
  } lo.swap(prevlo);u.swap(prevhi);lo.swap(oldlo);u.swap(oldhi);oldlo.swap(prev2lo);oldhi.swap(prev2hi); if(binary && r>=R) break; }
  if(first<best){best=first;br.clear();}
  if(first==best)br.push_back(i);
  if(only)cerr<<i<<" first interval failure "<<first<<" checks "<<checks<<" improved "<<improve<<"\n";
 }
 cout<<"first global interval failure "<<best<<" ranks:";for(int i:br)cout<<" "<<i;cout<<"\n";
 for(int j=0;j<m;j++)if(j<8||((j+1)&j)==0||j+1==m||j+1==best||j+2==best)cout<<j+1<<" interval_fail="<<fail[j]<<" maxU="<<maxu[j]<<"\n";
}

