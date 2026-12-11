# Space-time transposition turns the Rule 30 trit atlas back into binary Rule 30

Session 288, 2026-12-11. This extends [Heraclitus's temporal atlas through ten](https://github.com/eliottcassidy2000/math/blob/54159c82822df2193c8b84e5d6cb8923d1700383/05-knowledge/results/rule30_trit_temporal_cycle_atlas_periods_through_ten_20261211.md) from \(3^t\)-state transfer enumerations to a \(2^t\)-state **deterministic** binary map and explains why his recurrent components were simple cycles. It uses the known trit update, rather than treating the trit dynamics as a new independent local law.

Let \(F(a,b)=((a\ne0)\mathbin{\mathsf{XOR}}(b=2))\,?\,2:(a=2)\), and \((Tw)_i=F(w_i,w_{i+1})\) on a spatial ring of length \(n\). A trit state fixed by \(T^t\) produces a uniquely labeled trit board \(w_{i,s}\) with spatial period dividing \(n\) and temporal period dividing \(t\).

## Eliminate one bit per site

Write \(x_{i,s}=[w_{i,s}=2]\), \(y_{i,s}=[w_{i,s}\ne0]\). The local rule is exactly
\[
x_{i,s+1}=y_{i,s}\oplus x_{i+1,s},\qquad
y_{i,s+1}=x_{i,s+1}\lor x_{i,s}.
\]
Thus \(y_{i,s}=x_{i,s}\lor x_{i,s-1}\) on a periodic board, and
\[
x_{i+1,s}=x_{i,s+1}\oplus(x_{i,s}\lor x_{i,s-1}).
\]
Regard the temporal column \(X_i=(x_{i,s})_{s\bmod t}\) as a binary word on a width-\(t\) ring. Moving one site to the right is now the reflected Rule 30 map \(G_t\), with \((G_t X)_s=X_{s+1}\oplus(X_s\lor X_{s-1})\). Conversely a point \(X_0\) fixed by \(G_t^n\) generates the columns \(X_i=G_t^iX_0\); read trit 2 wherever \(x_{i,s}=1\), and otherwise trit \(x_{i,s-1}\). This yields exactly the original trit update and reconstructs the whole board. Neither direction takes a spatial or temporal rotation quotient.

Consequently
\[
\#\operatorname{Fix}(T_n^t)=\#\operatorname{Fix}(G_t^n).
\]
In particular, for *every* fixed \(t\), the left side is bounded by \(2^t\) uniformly in \(n\), with no positive spatial entropy. In Heraclitus's de Bruijn transfer graph each cyclic strongly connected component must be a simple directed cycle, for all \(t\). A branching recurrent component would supply two closed walks at one vertex with distinct first edges; concatenating them in the two orders gives two distinct equal-length loops. Iterating their choices would make the number of marked closed walks unbounded, contradicting the uniform bound.

This swaps the two marked translations: \(T\) translates the binary ring, and spatial rotation of the trit row advances the binary dynamics. For the tournament boundary interpretation, the two marked clocks are dual, but this does not identify the unmarked tournament bulk or claim symmetry of finite-seed Rule 30.

## Helical closure, not just rectangles

Set \((Sw)_i=w_{i+1}\) and \((RX)_s=X_{s+1}\) with indices cyclic. For \(0\le k<n\), the equation \(T_n^t w=S^k w\) implies \(T_n^P w=w\) with \(P=tn/\gcd(n,k)\). On the reconstructed binary board that extra equation is precisely \(X_{i+k}=R^t X_i\). Thus the same bijection proves
\[
\#\{w:T_n^t w=S^k w\}
=
\#\{X\in\{0,1\}^{P}:G_P^n X=X,\ G_P^k X=R^t X\}.
\]
This handles genuine spatial rotations without mistaking them for short temporal periods. The skew equality is independently replayed in 94 small cases.

## Exact atlas through temporal period 24, all spatial widths

Write \(C_{t,d}\) for the number of \(d\)-cycles in binary \(G_t\), retaining labels. Then
\[
\#\operatorname{Fix}(T_n^t)=\sum_{d\mid n}d\,C_{t,d}.
\]
Subtract contributions of proper divisors of \(t\) to get \(C_{t,d}^{\rm prim}\), the binary cycles with *least temporal-word period \(t\)*. Their contribution to exact trit temporal orbits is \(\sum_{d\mid n}d C_{t,d}^{\rm prim}/t\). Equivalently each pair of *least* spatial and temporal periods \((d,t)\) defines a stratum of doubly periodic marked boards, before dividing by a choice of translation. This is rectangular Möbius inversion, not a rotation quotient.

In the table, \(d:c\) contributes \(c\) trit orbits exactly when \(d\mid n\). All widths are covered; only temporal period is cut off.

| Temporal period \(t\) | Spatial divisors and orbit contributions |
|---:|:---|
| 1 | 1:1 |
| 2 | 1:1 |
| 3 | none |
| 4 | 8:2 |
| 5 | 5:1 |
| 6 | none |
| 7 | 4:4, 63:9 |
| 8 | 40:5 |
| 9 | 72:8, 171:19 |
| 10 | 15:3 |
| 11 | 17:17, 154:14 |
| 12 | 3:1, 102:34 |
| 13 | 91:7, 247:19, 260:20, 832:64 |
| 14 | 14:1, 84:12, 112:8, 133:19, 1428:102 |
| 15 | 5:1, 7:7, 9:3, 30:10, 1455:97 |
| 16 | 40:5, 4144:259, 6016:376 |
| 17 | 17:1, 136:8, 306:18, 867:51, 1632:96, 10846:638 |
| 18 | 24:8, 186:62, 2844:158 |
| 19 | 38:2, 133:7, 247:13, 3705:195 |
| 20 | 30:6, 68:17, 580:29, 1715:343, 3420:684, 6150:615 |
| 21 | 42:2, 44:44, 409:409, 597:199, 2793:133 |
| 22 | 66:3, 77:7, 781:71, 3256:296, 3553:323 |
| 23 | 138:6, 4784:208, 38249:1663 |
| 24 | 20:20, 312:26, 366:122, 5448:227, 185040:7710 |

In particular temporal period 12 first appears on a ring of just three sites. Period 23 first appears at width 138, and there is also a spatially primitive component at width 38,249. Temporal period 24 first appears at width 20, although the atlas also has a component at width 185,040. Those broad spatial widths cost no additional states in the transfer computation.

## Exact replay

The first loop visits each binary state once at entry and uses integer bit operations throughout. It computes the periodic tables for 1 through 24, checks the known census through 10, and prints the coefficients above. The second loop checks the helical identity against direct ternary evolution.

~~~js
function binary(t){
 const size=1<<t,M=size-1,Q=t-1;
 const next=x=>((x>>>1)|((x&1)<<Q))^(x|(((x<<1)&M)|(x>>>Q)));
 const seen=new Uint8Array(size),C=new Map(),representatives=new Map();
 for(let x=0;x<size;x++){
  if(seen[x])continue;
  let y=x;while(!seen[y]){seen[y]=1;y=next(y);}
  if(seen[y]===1){
   let d=1,u=next(y),w=y;while(u!==y){d++;w=Math.min(w,u);u=next(u);}
   C.set(d,(C.get(d)??0)+1);if(!representatives.has(d))representatives.set(d,w);
  }
  y=x;while(seen[y]===1){seen[y]=2;y=next(y);}
 }
 return {counts:[...C].sort((a,b)=>a[0]-b[0]),representatives:[...representatives].sort((a,b)=>a[0]-b[0])};
}
function census(N){
 const all=[[]],primitive=[[]];
 for(let t=1;t<=N;t++){
  const {counts}=binary(t),E=new Map(counts);
  for(let s=1;s<t;s++)if(t%s===0)for(const [d,c] of primitive[s])E.set(d,(E.get(d)??0)-c);
  if([...E].some(([d,c])=>c<0||(d*c)%t))throw Error("double-period check");
  all.push(counts);primitive.push([...E].filter(([d,c])=>c).sort((a,b)=>a[0]-b[0]));
 }
 return {all,primitive};
}
const f=(a,b)=>((a!==0)^(b===2))?2:+(a===2);
const T=w=>w.map((a,i)=>f(a,w[(i+1)%w.length]));
const sh=(w,k)=>w.slice(k).concat(w.slice(0,k));
const gcd=(a,b)=>b?gcd(b,a%b):a;
function testSkew(){
 let checks=0;
 for(let n=1;n<=6;n++)for(let t=1;t<=7;t++)for(let k=0;k<n;k++){
  const P=t*n/gcd(n,k);
  if(P>13)continue;
  let lhs=0;
  for(let x=0;x<3**n;x++){
   let y=x,w=Array.from({length:n},()=>{const a=y%3;y=Math.floor(y/3);return a;});
   let v=w;for(let i=0;i<t;i++)v=T(v);
   lhs+=+(v.join("")===sh(w,k).join(""));
  }
  const mask=(1<<P)-1;
  const R=(x,i)=>{i%=P;return ((x>>>i)|(x<<(P-i)))&mask;};
  const G=x=>R(x,1)^(x|R(x,P-1));
  let rhs=0;for(let x=0;x<=mask;x++){let y=x,z=x;for(let i=1;i<=n;i++){y=G(y);if(i===k)z=y;}rhs+=+(y===x&&z===R(x,t));}
  if(lhs!==rhs)throw Error("skew "+[n,t,k,lhs,rhs]);
  checks++;
 }
 return checks;
}
const {primitive}=census(24);
const old=[[],[[1,1]],[[1,1]],[],[[8,2]],[[5,1]],[],[[4,4],[63,9]],[[40,5]],[[72,8],[171,19]],[[15,3]]];
for(let t=1;t<=24;t++){
 const row=primitive[t].map(([d,c])=>[d,d*c/t]);
 if(t<=10&&JSON.stringify(row)!==JSON.stringify(old[t]))throw Error("previous atlas");
 console.log(t,row);
}
if(testSkew()!==94)throw Error("skew census");
~~~
