# Ordinary integer factoring reduces to one fixed Mondrian aspect search

The [balanced-semiprime reduction](https://github.com/eliottcassidy2000/math/blob/34e3f353f68fb94b91770c651a5717aec5803c2c/research/ramanujan-mondrian-balanced-aspect-factors-on-the-42-tile-profile.md) uses the published 42-piece prototype and a near-square aspect window. The balance promise can be removed. **Deterministic integer factoring reduces in polynomial time to finding an integer rectangle with this one fixed normalized profile, prescribed area, and width/height in the fixed interval [200/201,201/200].** Only the prescribed area varies. For one nontrivial factor the oracle queries form a nonadaptive batch of O(log N) areas. No claim is made that this search problem is NP-hard or that P=NP.

## Fixed grid and a genuinely collision-free window

Keep the axes marked. The [integer port law](https://github.com/eliottcassidy2000/math/blob/4f2bd209876cd0ea7de45e6af26901a48576d09a/research/mondrian-integer-port-divisor-law-and-primitive-rectangle.md) gives horizontal and vertical denominator lcms D_w=381150, D_h=2257920. Thus integral coordinates for the normalized profile are equivalent to W=D_w d and H=D_h e with positive integers d,e. Put r=D_h/D_w, with 1<r<6, R=201/200, and B=ceil(400/r)=68.

There is no orientation-preserving congruence after any positive axis stretch, since one would have existed in the published square. For a swapped congruence of named tiles i≠j, W/H must equal the published tile height h_i divided by the published tile width w_j. Because all published tile areas agree, the opposite ratio h_j/w_i is the same. An exact audit of the 861 ratios gives the nearest values below and above 1 as 220114125/222035968 and 266805000/264929280. Both are strictly outside [1/R,R]; consequently **every** integral box for the fixed profile with this aspect is perfect. This audit uses the [pinned 42-tile coordinates](https://github.com/skyho0526/perfect-mondrian-partition/blob/17e4caa35884f07043b6e4f767c47334f754e091/PerfectMondrian/Final.lean). It does not rely on the coprimality or size of any unknown factors.

## Balancing without knowing a factor

Given a composite integer N, first test divisors up through 420, an absolute constant. Otherwise write N=pq for its unknown smallest prime factor p>420 and complementary factor q≥p, not necessarily prime. Generate the integer sequence `a_0=400`, `a_(j+1)=a_j+floor(a_j/200)`. For every a in this sequence satisfying `R r a B<N`, query the fixed-profile search at total area

    A = D_w D_h · N a B.

The list has O(log N) terms, each of polynomial bit length (successive a's grow at least by a factor 1+1/400), and the bound is a rational arithmetic check. Any valid answer gives d e=N a B and `r/R ≤ d/e ≤ r R`. Consequently `max(d,e)²≤R r d e` and the filter forces both d,e<N. Because N divides de, `gcd(N,d)` is neither 1 nor N. Therefore every valid answer exposes a nontrivial factor, regardless of which admissible dimensions the search returns.

At least one query has a valid answer. The ideal scale is `t=r B q/p≥400`. Let a be the last sequence term at most t. Since each step grows by at most R, `1/R≤a/t≤1`. The choice d=ap, e=Bq therefore gives the required aspect `W/H=a/t` and exact target area. Moreover

    R r a B ≤ R (r B)² N / p² < N,

because `r B<400+r<406` and p>420. So this a is included. The collision-free audit ensures its affine stretch is a perfect tiling. No step of generating the actual queries needs p,q, or t. Polynomial-time primality tests and recursion give full prime factorization. If a purported search solver is promised only polynomial-time output on feasible areas, dovetail the batch with its polynomial time bound and verify any returned dimensions. Infeasible areas cannot produce a false factor because gcd is checked.

**Example.** For N=421·1,000,000,007, one included multiplier is a=954,911,321. It puts the returned normalized dimensions at `d=402017666141`, `e=68000000476`, physical dimensions `153229033449642150 × 153538561074769920`. Their width/height is within the fixed window; gcd(N,d)=421. The replay also verifies a square input and an input whose complementary factor is composite.

## Scope and transfer ledger

The mechanism also works for any fixed integer perfect square profile with labelled axes: choose a smaller fixed collision-free aspect window around 1, enough resolution in the geometric net, and a new absolute trial-division cutoff. It is a Turing reduction to a **search** problem. The bit-polynomial fixed-register integer check at a supplied side and the [denominator-ceiling recovery](https://github.com/eliottcassidy2000/math/blob/027fad09b3f910588c7783ed1642891c70f19e45/research/mondrian-marked-layout-exact-polynomial-integer-decision.md) do not return an aspect from prescribed area, and no reduction for square existence follows.

- [Capped-prime named intervals](https://github.com/eliottcassidy2000/math/blob/d70451290102ac103c55dfe74f5d3d86037d4bbe/research/gilbreath-gap-fourteen-253-start-height-1e55.md) keep an informative height filter on representatives instead of checking an unrestricted congruence only. Here a strict filter excludes all trivial factorizations from every oracle answer.
- [Alternating primorial bands](https://github.com/eliottcassidy2000/math/blob/e0905a3f5f2b32fc3a5f5a8b9ba3bee71d976600/research/gilbreath-alternating-unit-band-minimal-primorial-exponent.md) separate the forced factor from an adjustable multiplier. The small geometric net replaces, rather than implements, its analytic multiplier existence proof.
- [Principal-ray thresholds](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/01-canon/theorems/THM-2251-two-level-principal-ray-threshold-and-exposed-geodesic-face.md) distinguish a transfer along a marked ray from the unmarked ambient search. The aspect promise is essential to this factoring extraction, even though the inputs need not be balanced.

## Exact replay

The replay verifies the aspect interval independently of factors, and builds witnesses for three inputs using known factors only as test data.

```javascript
const Dw=381150n,Dh=2257920n,RN=201n,RD=200n,B=(400n*Dw+Dh-1n)/Dh;
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function probes(N){
 let A=[];for(let a=400n;RN*Dh*a*B<RD*Dw*N;a+=a/200n)A.push(a);return A;
}
function tiledByWitness(p,q){
 const N=p*q;let A=probes(N),prev=null;
 for(const a of A)if(Dw*a*p<=Dh*B*q)prev=a;
 if(prev===null)throw Error('witness');
 const d=prev*p,e=B*q,W=Dw*d,H=Dh*e;
 if(RN*W<RD*H||RD*W>RN*H||d*e!==N*prev*B||gcd(N,d)===1n||gcd(N,d)===N)throw Error('bad window');
 return [A.length,prev,d,e,W,H,gcd(N,d)];
}
function collisionAudit(T){
 let below=null,above=null,counts=0;
 const W=T.map(([x0,y0,x1,y1])=>BigInt(x1-x0)),H=T.map(([x0,y0,x1,y1])=>BigInt(y1-y0));
 for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++){
  let a=H[i],b=W[j];counts++;
  if(RN*a>=RD*b&&RD*a<=RN*b)throw Error('collision in fixed window');
  if(a<b&&(!below||a*below[1]>below[0]*b))below=[a,b,i+1,j+1];
  if(a>b&&(!above||a*above[1]<above[0]*b))above=[a,b,i+1,j+1];
 }
 return [counts,below,above];
}
const T=[[0,357772800,62092800,1073318400],[62092800,357772800,180633600,732582400],[0,0,124185600,357772800],[884352000,196355775,1012802560,542249400],[180633600,357772800,312345600,695101440],[124185600,35777280,262169600,357772800],[836183040,905612400,977478656,1220061150],[62092800,766656000,206976000,1073318400],[312345600,357772800,462873600,652935360],[1214653440,122984400,1366041600,416469900],[0,1073318400,151782400,1366041600],[262169600,76026720,419865600,357772800],[206976000,804988800,372556800,1073318400],[1199514624,1019957400,1366041600,1286762400],[151782400,1073318400,325248000,1329451200],[462873600,357772800,643507200,603741600],[419865600,122984400,609100800,357772800],[372556800,849710400,571253760,1073318400],[1012802560,196355775,1214653440,416469900],[325248000,1073318400,533406720,1286762400],[977478656,1019957400,1199514624,1220061150],[643507200,357772800,884352000,542249400],[571253760,905612400,836183040,1073318400],[609100800,196355775,884352000,357772800],[533406720,1073318400,836183040,1220061150],[1012802560,416469900,1366041600,542249400],[977478656,905612400,1366041600,1019957400],[609100800,122984400,1214653440,196355775],[533406720,1220061150,1199514624,1286762400],[643507200,542249400,1366041600,603741600],[571253760,849710400,1366041600,905612400],[462873600,603741600,1366041600,652935360],[419865600,76026720,1366041600,122984400],[372556800,804988800,1366041600,849710400],[325248000,1286762400,1366041600,1329451200],[312345600,652935360,1366041600,695101440],[262169600,35777280,1366041600,76026720],[206976000,766656000,1366041600,804988800],[180633600,695101440,1366041600,732582400],[151782400,1329451200,1366041600,1366041600],[124185600,0,1366041600,35777280],[62092800,732582400,1366041600,766656000]];
if(B!==68n||collisionAudit(T)[0]!==861)throw Error('fixed profile');
if(tiledByWitness(421n,1000000007n).at(-1)!==421n||tiledByWitness(431n,431n).at(-1)!==431n||tiledByWitness(443n,1000000007n*1000000009n).at(-1)!==443n)throw Error('factor extraction');
```
