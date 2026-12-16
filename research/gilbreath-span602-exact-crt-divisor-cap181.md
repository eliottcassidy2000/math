# The exact divisor cap for the strict span-602 cubic packet is 181

The minimum prime cap for a single CRT progression that forces every interior nonendpoint of this packet to be composite is **181**. The nine desired *half-offsets* are `(0,4,9,16,28,49,88,165,301)` and the physical gap vector is `(8,10,14,24,42,78,154,272)`. This closes the [167–191 bracket](https://github.com/eliottcassidy2000/math/blob/0761a11f01315d084c02a2b51361e2366c152c3b/research/gilbreath-three-sign-cubic-packet-divisor-cap-bracket.md) and supersedes the [173 exclusion](https://github.com/eliottcassidy2000/math/blob/7f5b04b111dd8de6c501439763c08bd4e010974d/research/gilbreath-span602-divisor-cap173-excluded.md).

## Upper certificate

Each entry `p:r` assigns the prime p to half-offsets congruent to r mod p. The legal assignment is:

~~~text
3:2 5:2 7:6 11:3 13:1 17:10 19:18 23:8 29:10 31:12 37:19 41:22 43:38 47:15 53:8 59:48 61:60 67:25 71:33 73:30 79:20 83:45 89:21 97:51 101:96 103:70 107:64 109:84 113:2 127:23 131:23 137:133 139:2 149:106 151:108 157:138 163:120 167:73 173:46 179:85 181:24
~~~

None of the nine endpoints is in a selected class, and all 293 other half-offsets are. With starts `a+jW` for integers j≥0, use the following CRT solution:

~~~text
a = 2279817609982243185748964345720707588279974837960989810509510046286755951
W = 5397346292805549782720214077673687806275517530364350655459511599582614290
~~~

Here W is twice the product of the odd primes through 181. Every physical position of opposite parity is even and greater than 2. The first changed phase compared with the cap-191 cover is at 43, in agreement with the [frozen-prefix obstruction](https://github.com/eliottcassidy2000/math/blob/fbea33ac7b3d3ecdb06fcbb33a3f303c3b1e3c8f/research/gilbreath-span602-frozen-prefix-67-exact-cap-191.md). The changed phases are 43, 59, 71, 79, 89, 97, 101, 103, 107, 113, 127, 131, 149, 179.

## Exact exclusion through 179

For residual set U and remaining prime p, let M_p be the largest size of any legal class intersected with U. If S=Σ M_p is smaller than |U|, prune. Otherwise the slack is S−|U|, and any class used at p must have size at least M_p minus that slack, since even all other maxima cannot pay a larger shortfall. When slack is below three, check the additional necessary condition that every point of U occurs in at least one class meeting this threshold. Both tests are necessary even before counting overlaps. The search tries every remaining legal phase meeting the bound, deduplicating only identical empty intersections, and returns infeasible at cap 179 after 8,090,216 visits. A solution at any smaller cap would extend to 179 by assigning arbitrary legal classes to the additional primes.

This is a statement about forcing composites, not about endpoint primality. The nine endpoint forms are admissible (at primes dividing W they avoid zero; other primes are larger than nine), but we do not prove or claim an actual consecutive-prime window or a proof of Gilbreath.

## Replay

Compile with `g++ -O3 -std=c++17 cap602.cpp -o cap602` and run `./cap602 179 181`. The first lines for the two caps are `179 0 8090216` and `181 1 12814763`; the latter prints the phase vector above.

```cpp
#include <bits/stdc++.h>
using namespace std;
struct Solver {
 int n,m0; long long calls=0;
 int p[70], r[70][302], c[70][302], h[70][302], mx[70],choice[70];
 vector<int> B[70][302], X;
 bool live[302]{};
 Solver(int cap){
  memset(c,-1,sizeof c); memset(h,0,sizeof h);memset(mx,0,sizeof mx);
  int E[]={0,4,9,16,28,49,88,165,301};
  for(int x=1;x<301;x++)if(find(begin(E),end(E),x)==end(E)){X.push_back(x);live[x]=1;}
  n=0;m0=X.size();
  for(int q=3;q<=cap;q+=2){bool prime=true;for(int i=0;i<n&&p[i]*p[i]<=q;i++)if(q%p[i]==0)prime=false;if(!prime)continue;
   p[n]=q; bool blocked[302]{};for(int x:E)blocked[x%q]=1;
   for(int x:X){int k=r[n][x]=x%q;if(!blocked[k])B[n][k].push_back(x);}
   for(int k=0;k<q;k++)if(!blocked[k]){int z=c[n][k]=B[n][k].size();h[n][z]++;mx[n]=max(mx[n],z);}
   n++;
  }
 }
 void move(int i,int x,int d){
  live[x]=(d==1);
  for(int j=i+1;j<n;j++){int &z=c[j][r[j][x]];if(z<0)continue;--h[j][z];z+=d;++h[j][z];mx[j]=max(mx[j],z);if(!h[j][mx[j]])--mx[j];}
 }
 bool go(int i,int m){
  ++calls;if(!m){for(int j=i;j<n;j++)choice[j]=-1;return true;}if(i==n)return false;
  int s=0;for(int j=i;j<n;j++)s+=mx[j];if(s<m)return false;
  const int slack=s-m;
  if(i>3&&slack<3){
   for(int x:X)if(live[x]){
    bool ok=false;for(int j=i;j<n&&!ok;j++){const int z=c[j][r[j][x]];ok=z>0&&z>=mx[j]-slack;}
    if(!ok)return false;
   }
  }
  for(int k=mx[i], bottom=max(0,m-s+mx[i]); k>=bottom;k--){
   bool empty=false;
   for(int a=0;a<p[i];a++)if(c[i][a]==k){
    if(!k&&empty)continue;if(!k)empty=true;
    int q[302],len=0;
    for(int x:B[i][a])if(live[x])q[len++]=x;
    assert(len==k);
    for(int j=0;j<len;j++)move(i,q[j],-1);
    choice[i]=a;
    if(go(i+1,m-k))return true;
    for(int j=0;j<len;j++)move(i,q[j],1);
   }
  }
  return false;
 }
};
int main(int argc,char**argv){
 for(int t=1;t<argc;t++){
 int cap=atoi(argv[t]);Solver S(cap); bool ok=S.go(0,S.m0);
 cout<<cap<<" "<<ok<<" "<<S.calls<<endl;
 if(ok){for(int i=0;i<S.n;i++)if(S.choice[i]>=0)cout<<S.p[i]<<":"<<S.choice[i]<<" ";cout<<endl;}
 }
}

```

## Finite endpoint screen on the cap-181 progression

For indices 0≤j<2^22, trial division through 2011 leaves 152,425 candidates; just two pass strong base two at the first five endpoints, and none passes the first six. These are necessary tests for primality here, so no index in this finite scan is a witness. As before, this is not an exclusion for the entire progression (or for other cap-181 progressions).

```js
function screen(E,n,W,K){
 const Z=new Uint8Array(K),P=[];
 for(let p=2;p<=2011;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
 for(const p of P){const q=BigInt(p),w=Number(W%q),b=Number(n%q);if(!w)continue;
  let inv=1;while(inv*w%p!==1)inv++;
  for(const h of new Set(E.map(e=>(p-(b+2*e)%p)%p*inv%p)))for(let i=h;i<K;i+=p)Z[i]=1;
 }
 function strong(n){let x=1n,a=2n,d=n-1n,s=0;while(d%2n===0n){d/=2n;s++}
  for(;d;d>>=1n){if(d&1n)x=x*a%n;a=a*a%n;}
  if(x===1n||x===n-1n)return true;
  for(let i=1;i<s;i++){x=x*x%n;if(x===n-1n)return true;}return false;
 }
 const count=Array(E.length+1).fill(0);
 for(let j=0;j<K;j++)if(!Z[j]){const a=n+BigInt(j)*W;count[0]++;for(let i=0;i<E.length&&strong(a+2n*BigInt(E[i]));i++)count[i+1]++;}
 return count;
}

const E=[0,4,9,16,28,49,88,165,301];
const a=2279817609982243185748964345720707588279974837960989810509510046286755951n, W=5397346292805549782720214077673687806275517530364350655459511599582614290n;
if(screen(E,a,W,2**22).join()!=="152425,11482,826,57,6,2,0,0,0,0")throw Error("endpoint screen");
```
