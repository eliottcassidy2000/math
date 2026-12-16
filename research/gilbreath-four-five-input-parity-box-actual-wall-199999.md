# Four- and five-input parity boxes on the actual Gilbreath wall

Keep the consecutive odd-prime half-gaps and wedge i<3t from the [shared-middle two-step replay](https://github.com/eliottcassidy2000/math/blob/07ba33e1b2af1650cec32e71e68ee2816303a5d8/research/fermat-gilbreath-shared-middle-parity-box-ceiling-replay.md). Holding **all inner inputs** fixed while eliminating the two endpoints gives exact independent-box bounds at ages three and four. Applying these bounds to the same actual-prime envelope further reduces false orange, and the finite left wall certifies through prime 199,999. This is a finite test of the method, not a new Gilbreath verification record or a uniform prime estimate.

## Exact local elimination

For a fixed integer h, the image of a parity interval I under x↦|x−h| is another full parity interval. Its endpoints are the nearest and farthest distance to h. This follows because each step before or after crossing h changes distance by two, and the two middle distances are the same if the parity grid straddles h. Hence a variable extreme input can travel alone down the extreme diagonal of an absolute-difference cone, keeping a single exact interval. The left and right variables are independent until the apex.

Equivalently, for a three-step cone with input (a,b,c,d), fix b,c. Let v=|b−c|. The first-row extreme variables occupy the two intervals I=|A−b| and J=|D−c|. For fixed v, the apex is the absolute difference of independent distances from v. Its maximum is
```
max(far(v,I) − near(v,J), far(v,J) − near(v,I)).
```
Maximize over the parity grids for b,c. For a four-step cone fix the three inner inputs b,c,d; the two central first differences p and q are fixed and the central second difference is |p−q|. Send the outer intervals through one additional distance from p or q, and use the same far-minus-near formula. This is exact on **independent** input boxes; deeper actual entries can be correlated, so it remains an upper bound, not an exact actual height. Exhaustive comparison against direct absolute-difference evaluation checked all 1,296 four-box and 7,776 five-box choices with caps 0 through 5.

## Actual consecutive-prime replay

The table counts wedge cells whose upper bound still exceeds 1. The exact row appears only as an independent lower and comparison in the implementation; it is never used to tighten the envelopes. A cold depth is the first whole row with upper bound at most 1.

| Method | Through 99,991: wedge left undecided | Cold depth | Through 199,999: wedge left undecided | Cold depth |
|---|---:|---:|---:|---:|
| Shared-middle age two | 16,648,656 | 8,675 | 64,204,360 | 14,685 |
| Add age three | 9,255,372 | 5,926 | 12,175,649 | 5,926 |
| Age three and dyadic ceiling tests | 2,126,714 | 3,147 | 3,044,022 | 3,925 |
| Also exact age four | **962,086** | **2,787** | **1,309,463** | **3,586** |

All four methods in the table keep the half-gap left bound binary for these two complete prefixes. The one-step-only baseline first fails at depth eight. The synthetic tape (1,1,2,3,6), realized by the increasing but **nonconsecutive** prime labels 3,5,7,11,17,29, still fools the age-three method at depth four: actual value 1, upper bound 3. The contrast reported here is specifically the **age-three failure**. No claim is made that any fixed window depth suffices in the infinite prime row.

## Replay

Compile the C++17 block with `g++ -O3` and pass the upper prime limit (100000 or 200000). Rows report exact, age one, age two, age three, age three plus ceilings, then age four plus ceilings. The ceiling tests retain the original guarded ages 4,8,16,32. The same named-parent principle is separate from the [Petersen overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/c6283a8b5d1bd48d004a11cd99aa3d37d7994995/concepts/petersen-seam-observation/README.md), [private-hole atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/77c46a3d641e0acd26827393e66552bf9d7cf24c/abstract-concepts/cyclic-wheel-span-and-private-holes.md), and [four-zero grid](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/four-zero-grid-pythagorean-curvature-and-prime-wheel.md) tests: keep the shared variables first, then optimize.

```cpp
#include <bits/stdc++.h>
using namespace std;
int two(int X,int Y,int Z){
 int l[3]={X&1,Y&1,Z&1},u[3]={X,Y,Z},m=0;
 for(int j:{0,2}){
  int k=2-j;
  auto eval=[&](int y){int d=y<l[k]?l[k]-y:y>u[k]?y-u[k]:(y-l[k])&1;
    m=max(m,max(abs(l[j]-y),abs(u[j]-y))-d);};
  eval(l[1]);eval(Y);
  for(int z:{l[k],u[k]})for(int delta:{-1,1})eval(clamp(z+delta*((z-l[1])&1),l[1],Y));
 }
 return m;
}
int project(int x,int y){return max(x-(y&1),y-(x&1));}

int hb; unordered_map<unsigned long long,int> memo3;
int near(int x,int a,int b){return x<a?a-x:x>b?x-b:(x-a)&1;}
int far(int x,int a,int b){return max(abs(x-a),abs(x-b));}
int three(int a,int b,int c,int d){
 if(make_pair(a,b)>make_pair(d,c)){swap(a,d);swap(b,c);}
 unsigned long long key=(((unsigned long long)a*hb+b)*hb+c)*hb+d;
 auto j=memo3.find(key);if(j!=memo3.end())return j->second;
 int best=0;
 for(int y=b&1;y<=b;y+=2)for(int z=c&1;z<=c;z+=2){
  int u=abs(y-z), am=near(y,a&1,a), aM=far(y,a&1,a),
      dm=near(z,d&1,d), dM=far(z,d&1,d);
  best=max({best,far(u,am,aM)-near(u,dm,dM),far(u,dm,dM)-near(u,am,aM)});
 }
 memo3[key]=best;return best;
}


unordered_map<unsigned long long,int> memo4;
int four(int a,int b,int c,int d,int e){
 if(make_pair(a,b)>make_pair(e,d)){swap(a,e);swap(b,d);}
 unsigned long long key=((((unsigned long long)a*hb+b)*hb+c)*hb+d)*hb+e;
 auto got=memo4.find(key);if(got!=memo4.end())return got->second;
 int best=0;
 for(int y=b&1;y<=b;y+=2)for(int z=c&1;z<=c;z+=2)for(int t=d&1;t<=d;t+=2){
   int p=abs(y-z),q=abs(z-t),w=abs(p-q);
   int a0=near(y,a&1,a),a1=far(y,a&1,a),e0=near(t,e&1,e),e1=far(t,e&1,e);
   int l=near(p,a0,a1),L=far(p,a0,a1),r=near(q,e0,e1),R=far(q,e0,e1);
   best=max({best,far(w,l,L)-near(w,r,R),far(w,r,R)-near(w,l,L)});
 }
 memo4[key]=best;return best;
}
int main(int argc,char**argv){
 int n=argc>1?atoi(argv[1]):100000;
 vector<bool> comp(n);
 for(int x=2;x*x<n;x++)if(!comp[x])for(int y=x*x;y<n;y+=x)comp[y]=true;
 vector<int> g;int last=3;
 for(int x=5;x<n;x+=2)if(!comp[x]){g.push_back((x-last)/2);last=x;}
 int N=g.size(),K=33;hb=1+*max_element(g.begin(),g.end());vector<vector<int>> E(K,g),A(K,g),B(K,g),C(K,g),D(K,g),S(K,g);
 long long wedge[6]={};int first[6]={-1,-1,-1,-1,-1,-1},cold[6]={-1,-1,-1,-1,-1,-1};
 for(int t=1;t<N;t++){
  int now=t%K,old=(t+K-1)%K,p2=(t+K-2)%K,p3=(t+K-3)%K,p4=(t+K-4)%K,mx[6]={};
  for(int i=0;i<N-t;i++){
   E[now][i]=abs(E[old][i+1]-E[old][i]);A[now][i]=project(A[old][i],A[old][i+1]);
   int b=project(B[old][i],B[old][i+1]);if(t>=2&&b>1)b=min(b,two(B[p2][i],B[p2][i+1],B[p2][i+2]));
   B[now][i]=b;
   int c=project(C[old][i],C[old][i+1]);if(t>=2&&c>1)c=min(c,two(C[p2][i],C[p2][i+1],C[p2][i+2]));
   if(t>=3&&c>1)c=min(c,three(C[p3][i],C[p3][i+1],C[p3][i+2],C[p3][i+3]));
   C[now][i]=c;
   int d=project(D[old][i],D[old][i+1]);if(t>=2&&d>1)d=min(d,two(D[p2][i],D[p2][i+1],D[p2][i+2]));
   if(t>=3&&d>1)d=min(d,three(D[p3][i],D[p3][i+1],D[p3][i+2],D[p3][i+3]));
   for(int age:{4,8,16,32})if(t>=age&&d>1){
    const auto &W=D[(t-age+K)%K];int m=0;bool bad=false;
    for(int j=i;j<=i+age;j++){const int h=W[j];m=max(m,h);if((h&1)&&(!(d&1)||h<d))bad=true;if(m>d)break;}
    if(m<=d&&(bad||(!(d&1)&&W[i]<d&&W[i+age]<d)))d-=2;
   }
   D[now][i]=d;
   int s=project(S[old][i],S[old][i+1]);if(t>=2&&s>1)s=min(s,two(S[p2][i],S[p2][i+1],S[p2][i+2]));
   if(t>=3&&s>1)s=min(s,three(S[p3][i],S[p3][i+1],S[p3][i+2],S[p3][i+3]));
   if(t>=4&&s>1)s=min(s,four(S[p4][i],S[p4][i+1],S[p4][i+2],S[p4][i+3],S[p4][i+4]));
   for(int age:{4,8,16,32})if(t>=age&&s>1){
    const auto &W=S[(t-age+K)%K];int m=0;bool bad=false;
    for(int j=i;j<=i+age;j++){const int h=W[j];m=max(m,h);if((h&1)&&(!(s&1)||h<s))bad=true;if(m>s)break;}
    if(m<=s&&(bad||(!(s&1)&&W[i]<s&&W[i+age]<s)))s-=2;
   }
   S[now][i]=s;int Z[]={E[now][i],A[now][i],b,c,d,s};
   assert(Z[0]<=Z[5]&&Z[5]<=Z[4]&&Z[4]<=Z[3]&&Z[3]<=Z[2]&&Z[2]<=Z[1]);
   for(int j=0;j<6;j++){if(Z[j]>1&&i<3*t)wedge[j]++;if(!i&&Z[j]>1&&first[j]<0)first[j]=t;mx[j]=max(mx[j],Z[j]);}
  }
  for(int j=0;j<6;j++)if(mx[j]<=1&&cold[j]<0)cold[j]=t;
 }
 cout<<N<<" "<<last<<" "<<memo3.size()<<" "<<memo4.size()<<"\n";for(int i=0;i<6;i++)cout<<i<<" "<<wedge[i]<<" "<<first[i]<<" "<<cold[i]<<"\n";
}

```
