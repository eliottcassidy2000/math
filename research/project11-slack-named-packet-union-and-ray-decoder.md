# Project 11 slack decoding with named packets and all lattice directions

This extends the [original one-ray decoder](https://github.com/eliottcassidy2000/absolute-shtuka/blob/52b6d0981068f1dce4953852552ecbca998a0f87/sources/project11-slack-error-locator-floor-sum-decoder.md) for the [unit-B chart](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d7a0f9b061d3ebdad7c9e2618f444f4434d0a547/sources/project11-unit-B-chart-and-slack-height-detection.md). It concerns reconstruction of the normalized additive coordinate only.

## The error bound should charge a union, not a square

After trimming the lost digits, let the pairwise coprime labeled moduli be R_i, their product M, and the CRT address r. A candidate is V=c/Q, Q=mc+d, 0<=d<m, Q<=X, gcd(Q,M)=1. Its error set E contains exactly the failed packets. Allow a downward-closed family F of error sets, such as all sets of at most one packet with product at most B. Put

    D = max_(E,F in allowed family) product_(i in E union F) R_i.

For different candidate fractions, the determinant N=c'Q-cQ' is a nonzero multiple of M / product_(i in E union F) R_i because both candidates agree outside the union. Also mN=dQ'-d'Q, so |N| <= floor(X(m-1)/m). Therefore D X(m-1)<mM suffices for uniqueness. For one error, D is the product of the two largest eligible moduli (use 1 for missing entries), not the square of the largest. With a validated candidate (Q,d,E) the bound can instead use max(dX,(m-1)Q) in place of X(m-1), and only unions containing its known E.

This is the same integer determinant used in the [Chan–Pak shared-apex seam](https://github.com/eliottcassidy2000/math/blob/9f80e754ded6c63b4ecaf569dac90d565cfb2f8d/05-knowledge/results/chanpak_decimal_kernel_20261122/E15-FAREY.md). The seam forces absolute determinant 1; the slack comparison forces divisibility and wins by making the first nonzero determinant too large. The related [Collatz weighted-mediant replay](https://github.com/eliottcassidy2000/math/blob/9f80e754ded6c63b4ecaf569dac90d565cfb2f8d/04-computation/experiments/collatz_ck_fixed_points_20260930_klein_farey.py) reads denominator cancellation from the determinant, not from separate heights.

## Decode outside the one-ray box

Retain the old lattice z = a q modulo L=mM, a=1-mr. Its search box is 1<=q<=K=BX, 0<=z<=Y=B(m-1), assuming Y<L. Every valid coordinate is present: the product b of its failed packet moduli gives the point (bQ,bd). The converse need not hold, even for the direction of the first point.

Let C(N) count the points with q<=N by the original two floor sums. If the first point on a discovered ray is (q_j,z_j), all other lattice points on that ray are its positive integer multiples: the lattice intersection with the rational line is cyclic. The number of those multiples in the box and with q<=N is

    min(floor(N/q_j),floor(Y/z_j)), or floor(N/q_j) if z_j=0.

Subtract this for every known ray before doing the next binary search. The residual count is still monotone and gives the first point on an unseen ray. This enumerates directions without scanning denominators or guessing bad packet positions. It is output-sensitive in the number of *lattice* rays, not necessarily the number of surviving fractions. For general Y, add floor(Y/L)N to the original indicator sum with Y replaced by Y mod L. Several rays can then share the smallest q, so take the smallest allowed z on that vertical line not belonging to any ray already removed.

Validate a ray by reducing it to primitive integer coordinates (Q0,d0). The shortest lift satisfying Q=d mod m has multiplier k=m/gcd(m,Q0-d0). Test Q<=X, d<m, and gcd(Q,M)=1 at that lift, then test the full named discrepancy pattern. If the shortest lift fails, all other lifts fail: either a size bound remains broken, a nonunit remains a nonunit, or the same normalized fraction fails the same packets for every unit lift. Thus this returns the exact list of normalized coordinates. The compiler can stop at its first vetted result whenever a uniqueness budget applies.

This composes with the [known denominator divisor G](https://github.com/eliottcassidy2000/math/blob/dd4a575cd3885f2a64f3c34141b890c2757c5fec/research/ramanujan_project11_slack_decoder_known_denominator_factor.md): use horizontal coordinate Q/G, slope G(1-mr), width B floor(X/G); in primitive coordinates (T0,d0) the shortest multiplier is m/gcd(m,GT0-d0), and both sides of the comparison determinant divide by G. The uniqueness bound thus uses floor(X/G) and still charges the exact error union. The exhaustive small-bank comparison uses G=1. The separate G=27 replay removes the mod-19 packet as well: M=20825, the union bound is 215600<17M=354025, but the squared bound is 422576>17M. The combined decoder still recovers 14/243. A prime-power-only source can apply a further witness check; it is not used for uniqueness here.

## Exact replay

With m=17, Q=243, X=300, packet moduli (25,49,17,19), and the corrupted 49 packet, M=395675. The 17^2 slack reading still loses one digit. The old area test fails: 49^2*300*16=11524800 exceeds 17M=6726475. The named union test passes: 49*25*300*16=5880000. There are **two** lattice directions, starting at (4,565) and (11907,245). The first is spurious; the second gives 14/243. Removing the entire spurious direction is essential for this floor-sum decoder.

The BigInt replay also compares complete lists against direct denominator enumeration in 18522 small cases. This gives a finite normalized-coordinate decoder, not the global Lean selector or an absolute shtuka.

```js

const mod=(a,m)=>(a%m+m)%m;
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
function inv(a,m){let [r,s,u,v]=[a,m,1n,0n];while(s){const q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v];}if(r!==1n)throw Error("nonunit");return mod(u,m);}
function floorSum(n,m,a,b){let ans=0n;while(1){if(a>=m){ans+=n*(n-1n)/2n*(a/m);a%=m;}if(b>=m){ans+=n*(b/m);b%=m;}const y=a*n+b;if(y<m)return ans;[n,b,a,m]=[y/m,y%m,m,a];}}
function rays(m,X,B,r,M,G=1n){
 const L=m*M,K=B*(X/G),Y=B*(m-1n),a=mod(G*(1n-m*r),L),tail=Y%L;
 const rays=[];
 function count(N){let c=(1n+Y/L)*N+floorSum(N,L,a,a)-floorSum(N,L,a,a+L-1n-tail);
 for(const [q,z] of rays){const cq=N/q; c-= z && Y/z<cq ? Y/z : cq;} return c;}
 while(count(K)){
  let lo=1n,hi=K;while(lo<hi){const mid=(lo+hi)/2n;if(count(mid))hi=mid;else lo=mid+1n;}
  const occupied=new Set();for(const [q,z] of rays)if(lo%q===0n)occupied.add(String(z*(lo/q)));
  let z=mod(a*lo,L);while(occupied.has(String(z)))z+=L;
  if(z>Y)throw Error('no next point');rays.push([lo,z]);
 }
 return rays;
}
function candidates(m,X,B,r,M,packets,maxBad,G=1n){
 const found=rays(m,X,B,r,M,G), valid=[];
 for(const [q,z] of found){const g=gcd(q,z),Q0=G*(q/g),d0=z/g;
  const k=m/gcd(m,Q0-d0), Q1=k*Q0, d=k*d0;
  if(Q1>X||d>=m||gcd(Q1,M)!==1n)continue;
  const c=(Q1-d)/m;
  const E=packets.filter(([R,v])=>mod(c-v*Q1,R)).map(([R])=>R);
  if(E.length<=maxBad&&E.reduce((x,y)=>x*y,1n)<=B){const h=gcd(c,Q1);valid.push([c/h,Q1/h]);}
 }
 return [found,valid];
}
function check(G=1n,drop19=false){
 const m=17n,Q=243n,d=5n,X=300n,B=49n;
 let r=0n,M=1n;const packets=[];
 for(const [p,n,error] of [[5n,2n,0n],[7n,2n,9n],[17n,2n,0n],[19n,1n,0n]]){
   if(drop19&&p===19n)continue;
   let s=0n,ms=m;while(ms%p===0n){ms/=p;s++;}
   const R=p**(n-s),raw=mod(d*inv(Q,p**n)+error,p**n),x=1n-raw;
   if(x%p**s)throw Error("unusable");
   const v=mod(x/p**s*inv(ms%R,R),R);
   r+=M*mod((v-r)*inv(M%R,R),R);M*=R;packets.push([R,v]);
 }

 return [M,r,...candidates(m,X,B,r,M,packets,1,G)];
}
const result=check();
if(String(result[3])!=="14,243"||String(result[2])!=="4,565,11907,245")throw Error(String(result));
const combined=check(27n,true);if(String(combined[3])!=='14,243')throw Error('combined');
let checks=0;
for(const bank of [[2n,3n,5n],[3n,4n,7n],[4n,5n,9n]]){
 const M=bank.reduce((x,y)=>x*y);
 for(let m=2n;m<=8n;m++)for(let B=1n;B<=9n;B++)for(let r=0n;r<M;r++){
  const X=24n,packets=bank.map(R=>[R,r%R]);
  const [,actual]=candidates(m,X,B,r,M,packets,2), expected=new Set();
  for(let Q=1n;Q<=X;Q++){if(gcd(Q,M)!==1n)continue;
   const c=Q/m,E=bank.filter(R=>mod(c-r*Q,R));
   if(E.length<=2&&E.reduce((a,b)=>a*b,1n)<=B){const h=gcd(c,Q);expected.add(String([c/h,Q/h]));}
  }
  if(String(actual.map(String).sort())!==String([...expected].sort()))throw Error("list mismatch");
  checks++;
 }
}
console.log(JSON.stringify(result,(_,v)=>typeof v==="bigint"?String(v):v));console.log(JSON.stringify(combined,(_,v)=>typeof v==='bigint'?String(v):v));console.log(checks);

```
