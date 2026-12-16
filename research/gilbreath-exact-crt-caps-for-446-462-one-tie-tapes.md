# Exact composite-cover caps for the two minimal one-tie tapes

The [446 and 462 wheel minima](gilbreath-width-eight-one-literal-tie-wheel-frontier.md) concern two different one-tie promises. Their optimal **interior composite-cover** caps are also different. This sharpens the earlier [full CRT covers](fermat-gilbreath-sole-tie-446-462-full-crt-cover.md) for the same two templates.

| Span and tie | Desired half-offsets | Least odd prime cap | Exhaustive failure | Visits on failure | Visits on first success |
|---|---|---:|---:|---:|---:|
| 446, one majority tie | 0,4,9,15,24,39,67,123,223 | **149** | 139 | 1,103,402 | 2,144,568 |
| 462, one minority tie | 0,1,3,7,15,30,58,118,231 | **151** | 149 | 464,980 | 94,315,654 |

The cap is the greatest odd prime one is allowed to use in a **single** CRT progression. For each such prime p, choose one class of half-offsets r modulo p, avoiding the desired endpoints. A start a with a+2r≡0 mod p makes every unwanted offset covered by p composite once a exceeds the cap. Opposite-parity integer sites are even, and prime 2 is not included in the odd cap. The minimum is unchanged upon reflection: for span 2h, replace each class r by h−r mod p.

## Upper certificates

For 446 the classes p:r are
```
3:2 5:1 7:5 11:8 13:3 17:3 19:2 23:22 29:28 31:3 37:19 41:27 43:13 47:37 53:49 59:28 61:10 67:13 71:29 73:7 79:69 83:25 89:79 97:72 101:11 103:60 107:58 109:90 113:64 127:48 131:43 137:73 139:18 149:70
```
For 462 they are
```
3:2 5:4 7:4 11:5 13:9 17:6 19:16 23:5 29:5 31:12 37:5 41:37 43:33 47:38 53:21 59:53 61:13 67:23 71:70 73:31 79:17 83:45 89:44 97:66 101:55 103:14 107:106 109:36 113:103 127:75 131:52 137:10 139:56 149:138 151:72
```
Direct set verification covers 215 and 223 unwanted odd sites, respectively. In each case all nine endpoint forms stay admissible: every prime dividing the progression step avoids zero at those endpoints, and every other prime is greater than nine.

## Why the lower certificates are exhaustive

Use the [span-602 branch rule](gilbreath-span602-exact-crt-divisor-cap181.md). At a node with uncovered set U, let M_p be the largest cover by any legal class of remaining prime p. If their sum is below |U|, that node is impossible. Otherwise put s=Σ M_p−|U|. Every class used in any solution must cover at least M_p−s sites at its prime. When s<3 we also check that every missing site occurs in some class passing its prime's threshold. These are merely necessary tests and so cannot remove a solution. The explicit search tries every remaining class meeting the bounds, merging only empty intersections. Infeasibility at 139 or 149 excludes all smaller caps by monotonicity, and the displayed next primes are consecutive.

Compile the replay and run `./tiecap 0 139 149` and `./tiecap 1 149 151`.
```cpp
#include <bits/stdc++.h>
using namespace std;
struct Solver {
 int n,m0; long long calls=0;
 int p[70], r[70][302], c[70][302], h[70][302], mx[70],choice[70];
 vector<int> B[70][302], X;
 bool live[302]{};
 Solver(int cap,int which){
  memset(c,-1,sizeof c); memset(h,0,sizeof h);memset(mx,0,sizeof mx);
  vector<int> E=which==0?vector<int>{0,4,9,15,24,39,67,123,223}:vector<int>{0,1,3,7,15,30,58,118,231};
  for(int x=1;x<E.back();x++)if(find(E.begin(),E.end(),x)==E.end()){X.push_back(x);live[x]=1;}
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
 int which=atoi(argv[1]); for(int t=2;t<argc;t++){
 int cap=atoi(argv[t]);Solver S(cap,which); bool ok=S.go(0,S.m0);
 cout<<cap<<" "<<ok<<" "<<S.calls<<endl;
 if(ok){for(int i=0;i<S.n;i++)if(S.choice[i]>=0)cout<<S.p[i]<<":"<<S.choice[i]<<" ";cout<<endl;}
 }
}

```

## Finite endpoint screen on the two certified progressions

Writing starts as a+jW, the exact representatives are:
```
446: a=381329688096917347983780402181317996709425945464196681263
     W=1492182350939279320058875736615841068547583863326864530410
462: a=206142523856183446612362591601209099568365934876516163632097
     W=225319534991831177328890236228992001350685163362356544091910
```

At 0≤j<2²², trial division through 2011 followed by strong base-two tests gives:
```
446: 103945, 9532, 888, 89, 10, 0, 0, 0, 0, 0
462: 110322, 10056, 871, 67, 8, 1, 0, 0, 0, 0
```
Each row starts with the number passing the trial division on all nine endpoints, then counts successive prefixes passing the additional necessary tests. Hence neither particular progression realizes the full tape in that finite index range. This is not an obstruction for other residue covers or later starts. An admissible progression plus a prime-tuples conjecture would give actual consecutive-prime realizations; nothing here proves such an occurrence or settles Gilbreath.

```js
function verify(E,phases,K=1<<20){
 const blocked=new Set(E);
 for(const [p,r] of phases)if(E.some(x=>x%p===r))throw Error("endpoint killed");
 for(let x=1;x<E.at(-1);x++)if(!blocked.has(x)&&!phases.some(([p,r])=>x%p===r))throw Error("miss");
 let a=1n,W=2n;
 for(const [p,r] of phases){const q=BigInt(p);let n=0n;while((a+n*W+BigInt(2*r))%q)n++;a+=n*W;W*=q;}
 if(a<=BigInt(phases.at(-1)[0]))a+=W;
 const P=[];for(let p=3;p<=2011;p+=2)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
 const Z=new Uint8Array(K);
 for(const p of P){const q=BigInt(p),w=Number(W%q),res=Number(a%q);if(!w)continue;let inv=1;while(inv*w%p!==1)inv++;
   for(const o of new Set(E.map(x=>(p-(res+2*x)%p)%p*inv%p)))for(let j=o;j<K;j+=p)Z[j]=1;
 }
 function strong(n){let d=n-1n,x=1n,p=2n,l=0;while(!(d&1n)){d>>=1n;l++}for(;d;d>>=1n){if(d&1n)x=x*p%n;p=p*p%n;}if(x===1n||x===n-1n)return true;for(let i=1;i<l;i++){x=x*x%n;if(x===n-1n)return true;}return false;}
 const hits=Array(E.length+1).fill(0);for(let j=0;j<K;j++)if(!Z[j]){hits[0]++;const x=a+W*BigInt(j);for(let k=0;k<E.length&&strong(x+2n*BigInt(E[k]));k++)hits[k+1]++;}
 return {a:String(a),W:String(W),hits};
}
const R446="3:2 5:1 7:5 11:8 13:3 17:3 19:2 23:22 29:28 31:3 37:19 41:27 43:13 47:37 53:49 59:28 61:10 67:13 71:29 73:7 79:69 83:25 89:79 97:72 101:11 103:60 107:58 109:90 113:64 127:48 131:43 137:73 139:18 149:70";
const parse=s=>s.split(" ").map(u=>u.split(":").map(Number));
const R462="3:2 5:4 7:4 11:5 13:9 17:6 19:16 23:5 29:5 31:12 37:5 41:37 43:33 47:38 53:21 59:53 61:13 67:23 71:70 73:31 79:17 83:45 89:44 97:66 101:55 103:14 107:106 109:36 113:103 127:75 131:52 137:10 139:56 149:138 151:72";
console.log(verify([0,4,9,15,24,39,67,123,223],parse(R446),1<<22));
console.log(verify([0,1,3,7,15,30,58,118,231],parse(R462),1<<22));
```
