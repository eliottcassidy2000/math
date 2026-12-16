# First-block landing 5 is excluded through 75, and a separate landing-4 tape fails a shared three-bit check

Fix the published genuine (32,32) square-join pair. This concerns a third fresh raw-square join from a smaller positive source on its original repeated 110 ascent, with no seam assumption. The [whole-ascent cutoff 70](https://github.com/eliottcassidy2000/math/blob/13caa4a4c536d3a9a65aae237f54d615ff449338/research/collatz-third-square-join-exclusion-70-shared-parity.md) and [later-block cutoff 75](https://github.com/eliottcassidy2000/math/blob/6610e56ecb71de5d9506eb987185a5796a653db5/research/collatz-third-square-join-later-blocks-excluded-through-75.md) leave the first eligible block as the place to test. **Landing 5 in that block is now excluded through length 75.** At landing 4 the separate example below is rejected; no layer-wide claim there is made in this note.

## Landing 5 replay

Use the pinned height and marked ternary bounds in the [67-step engine](https://github.com/eliottcassidy2000/abstract-structures/blob/de2548d4823c17d699ea9aab8981218f5e6018d3/concepts/guarded-computation/collatz-third-fresh-square-join-67-prime-13121.md). Here q=1,r=2 and j=5 throughout, and the pinned residue is B=30838685117 modulo 3^22. The engine below runs all layers through 75 at once, so a prefix may remain if it can continue to *any* of those layers. The stamped terminal tests do not use the register as an exact seed. The dyadic gate checks each rung before stabilization. Its calculation divides out the smaller of the valuations t and v, where t=3k−j and v=v2(co); only three known bits of the residual odd part are needed. The continuation cutoff uses the same signed affine slope and intercept as the cited proof. The vectors (height-and-ternary, dyadic) for lengths 71–75 are

    (301,23), (326,24), (2953,299), (3305,324), (3684,350).

Each of the 1,020 dyadic candidates at these five lengths fails the cited [61-step engine's](https://github.com/eliottcassidy2000/abstract-structures/blob/78783b0492138447b9696b81106d292f45a2fc85/concepts/guarded-computation/collatz-third-square-join-61-common-pell-phases.md) `check` or `test3(t,3000)`. The single candidates at 69 and 70 are rejected by 5 and 7 respectively. The later-block proof is not used to prune landing 5.

Compile and run, writing stdout to `tapes.jsonl`. Keep the arithmetic kernels of the 61-step engine, omit the original enumeration/driver, and feed each JSON row to `check(t); if (z==="open") z=test3(t,3000)||"open";`. All 1,022 rows fail. The C++ replay uses 128-bit integers for the fixed horizon 75, not a bound-free integer routine.

```cpp
#include <bits/stdc++.h>
using namespace std;
using I=__int128_t; using U=__uint128_t;
I p2[126],p3[79],a[79],target[79][79],F[79];
const I B=30838685117LL;
long long total[79],dy[79];
int r,j,g,d,L; I A,tw;
char w[84];
string st(I v){if(v<0)return "-"+st(-v);if(!v)return "0";string s;for(;v;v/=10)s+=char('0'+v%10);reverse(s.begin(),s.end());return s;}
I mod(I x,I y){auto v=x%y;return v<0?v+y:v;}
int v2(U n){if(!n)return 128;uint64_t lo=n;return lo?__builtin_ctzll(lo):64+__builtin_ctzll(uint64_t(n>>64));}
bool square(U z,int N,I dh){if(!z)return true;int v=v2(z);return !(v%2)&&(((z>>v)*U(dh))&((U(1)<<min(3,N-v))-1))==1;}

void dfs(int l,int h,I c){
  I dh=p3[h],D=tw*dh,b=tw*c;
  int tt=min(h,g+22);
  I q=mod(b+F[l],p3[tt]);
  if(q)return;
  if(l>=69 && (a[l]<D || (a[l]==D&&b<-5*D))){
   total[l]++; I co=c-d*dh, ca=a[l]+A*dh;
   int v=v2(U(co));
   for(int k=7;k<=max(7,(v+j+5)/3);k++){
    int t=3*k-j,shift=min(v,t),N=t+3-shift;
    U res=(U(co)>>shift)+(t-shift>=3?0:U(ca)<<(t-shift));
    U z=res&((U(1)<<min(3,N))-1);
    bool ok;
    if(v<t)ok=!(v&1)&&((z*U(dh))&7)==1;
    else if(z==0)ok=true;
    else{int u=v2(z);ok=!((t+u)&1)&&(((z>>u)*U(dh))&((U(1)<<(3-u))-1))==1;}
    if(ok){dy[l]++;w[l]=0;cout<<"["<<j<<","<<l<<","<<h<<",\""<<st(c)<<"\",\""<<w<<"\",7,\""<<st(ca)<<"\",\""<<st(co)<<"\"]\n";break;}
   }
  }
  if(l==L)return;
  int n=L-l;
  I aa=a[L],dd=D*p3[n],bb=(b+D)*p2[n]-dd;
  if(aa>dd||(aa==dd&&bb>=-5*dd))return;
  if(a[l]>=D&&h<g+22&&mod(b+F[l],p3[h+1])==0)return;
  w[l]='0';dfs(l+1,h,2*c);
  w[l]='1';dfs(l+1,h+1,2*c-dh);
}
int main(int argc,char**argv){
 L=argc>1?atoi(argv[1]):75;
 int only=2;
 p2[0]=p3[0]=1;for(int i=1;i<126;i++)p2[i]=2*p2[i-1];for(int i=1;i<79;i++)p3[i]=3*p3[i-1];
 for(r=1;r<=2;r++){
  if(only&&r!=only)continue;
  j=3+r;g=2+r;d=r==1?7:10;A=p3[g];tw=p2[j];
  for(int i=1;i<=L;i++){a[i]=A*p2[i];F[i]=a[i]*B;}
  w[0]='0';dfs(1,0,-2*d);
  cerr<<"landing "<<j<<"\n";for(int i=69;i<=L;i++){cerr<<i<<" "<<total[i]<<" "<<dy[i]<<"\n";total[i]=dy[i]=0;}
 }
}

```

## A distinct length-75 landing-4 tape

    001110001111110000101101101101101001101110110100111111110111111110101101011

This is not the [published 5/31 candidate](https://github.com/eliottcassidy2000/math/blob/b0abb134152ce96237c17d9e1d5d8243ecb52f37/research/collatz-length75-candidate-shared-parity-veto-at-5-and-31.md). It has 49 odd inverses, not 48. It survives the prior separate-prime bank (primes below 10,003 plus 13,121), but fails the joint 7/31 test. If all intervening primes are added instead, the first separate veto is 10,369. Use the [marked-prefix `v_classes` engine](https://github.com/eliottcassidy2000/math/blob/b5dfbe1e93754fa23791bde9b5051b7cd79b505b/research/collatz-third-square-join-exclusion-65-marked-prefix.md) with 
```js
const w="001110001111110000101101101101101001101110110100111111110111111110101101011";
const t=[4,75,49,"-1147291478993829690963711",w,7,
 "7481113049526516665090577","-2822386783608152398094292"];
```
It gives the ternary exponent classes 159009148861 and 1006297758304 modulo 1694577218886. As in the [shared residue method](https://github.com/eliottcassidy2000/math/blob/aabe4b8146771e85bfee552a9cfdf56880f2b424/research/collatz-landing-four-length73-mod-seven-shared-exponent-veto.md), for each prime use every residue of the Pell-unit period, keep only residues compatible with one complete tuple of the ternary, integrality and dyadic classes, then require the cleared sum to be square:
```js
const [F,A,B,phase]=v_classes(t);
const same=(a,m,b,n)=>(a-b)%v_gcd(m,n)===0n;
const out=[];
for(const [p,d] of [[7n,8n],[31n,32n]]){
 let z=v_S;const m=[];
 for(let a=0n;a<d;a++,z=v_mul(z,v_U,p)){
  const x=v_mod((A*z[1]*z[1]+B)*F,p);
  if(x!==0n&&powmod(x,(p-1n)/2n,p)!==1n)continue;
  if(phase.some(([r,M])=>same(a,d,r,M)&&v_E.some(e=>
      same(a,d,e,v_P-1n)&&same(r,M,e,v_P-1n)&&v_ES.some(s=>
      same(a,d,s,131072n)&&same(r,M,s,131072n)&&same(e,v_P-1n,s,131072n)))))m.push(Number(a));
 }
 if(z[0]!==1n||z[1]!==1n)throw Error("period");
 out.push(m);
}
if(JSON.stringify(out)!=="[[5],[24]]")throw Error("shared exponent masks");
```
Thus 7 requires e=5 mod 8, while 31 forces e=24 mod 32, hence 0 mod 8. This is a different genuine application of the [Gilbreath shared phase](https://github.com/eliottcassidy2000/math/blob/77bd18b5a62c1e2f430ad6db2742d9a893c99d5c/research/gilbreath-shared-phase-single-patch-finite-wedge-999983.md) and the [shared-witness CRT](https://github.com/eliottcassidy2000/math/blob/9eea732e7156c29d07722866a385f3e02186ab9b/research/collatz-common-exponent-shared-digit-tree-and-cycle-tests.md). It makes no claim that every tape at landing 4 is excluded at this length, or that general Collatz is settled.
