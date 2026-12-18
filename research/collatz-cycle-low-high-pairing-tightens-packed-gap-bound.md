# Low–high pairing strengthens the packed Collatz gap bound

On [Banthia's stated trajectory inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), every nontrivial positive cycle has **at least 44,967,144,310,771 distinct odd sites at or above twice its minimum**. No upper bound on period is assumed. This sharpens the previous [suffix budget result](https://github.com/eliottcassidy2000/math/blob/430495ad8ca436658b8875565a913f5556ce807f/research/hardy-collatz-dyadic-gap-suffix-halving-budget.md), not a convergence proof.

Let m be the minimum, k the number of odd sites, s the number at least 2m, and Λ=h log 2−k log 3>0. Mark all odd sites x with 3x+1<4m. Each marked x must have exactly one halving, since two or more would land below m. Thus its next odd site is ≥(3m+1)/2. Match x to this successor. The matches are disjoint: the map is a permutation, and no image is marked. Each pair contributes ≤5/(3m) to the sum of reciprocals. Every unmatched site contributes ≤3/(4m−1)≤5/(6m) (m≥3). A site at least 2m saves another 1/(6m) whether it is paired or unmatched. Consequently
```
Λ ≤ (1/3) Σ_x (1/x) ≤ (5k−s)/(18m).
```
This is a separate registered pairing, inspired by the archive's sum-preserving signed two-rail Collatz pairing, its square-sum attachment ports, and the normalization of the odd-square triangle charts. It uses named actual successors, not an independence model.

Keep both width charges for the ordered gap graph. The sum of ordinary widths is less than m, with Hardy's integer chain charge F(t)=2Σ_(j<t)3^(t−1−j)2^floor(log₂ 3^j). The sum of logarithmic widths is less than log 2, with chain charge t·3^(t−1)/m from the [packed log-gap lemma](https://github.com/eliottcassidy2000/math/blob/25dc6fafd9526f11650b90b2b114f31c644c6328/research/collatz-all-period-packed-log-gap-band-bound.md). Both are convex costs, so the balanced lower price for b=min(g,3s+1) chains applies independently to g=k−s−1 gaps. Freeze any previously certified lower bound S₀ on s; use the common upper cutoff (5k−S₀)/(18Λ) for m. This keeps each binary search monotone. Three passes suffice for the displayed result; subsequent passes are not needed for it.

Below is exact BigInt replay on the 447 admissible pairs through ordinary period 2·10^17. Beyond that, h/k≤8/5 gives k>7.6·10^16. If s were below the displayed bound, then g>.99k. For 7.6·10^16<k≤10^19 the second rational window of the packed log-gap lemma gives g/r<41, impossible since k>7.6·10^16 while 124s+42<6·10^15. For k>10^19 use its Laurent tail; even using the weaker return-product bound k/(3m), (s+1)+(3s+1)·42321<10^19. So the finite-list minimum holds at every period.

```javascript
const S=10n**65n;
function logI(d) {
 let x=0n; for(let j=0n;j<70n;j++) x+=2n*S/((2n*j+1n)*d**(2n*j+1n));
 const den=141n*d**139n*(d*d-1n);
 return [x,x+70n+(2n*S+den-1n)/den];
}
const [l2,u2]=logI(3n),[l3,u3]=logI(2n);
const p=766512153894657n,q=483615324366283n,P=6815479227973696n,Q=4300088629776831n;
const N=P+Q,M=p+q,cap=200000000000000000n,F=[0n],G=[0n];
for(let l=1;l<=201;l++){
 const z=3n**BigInt(l-1);
 F.push(3n*F.at(-1)+(2n<<BigInt(z.toString(2).length-1)));
 G.push(BigInt(l)*z);
}
let count=0,best=null;
for(let u=1n;N*u<=cap;u++) for(let v=0n;N*u+M*v<=cap;v++){
 const k=Q*u+q*v,h=P*u+p*v,D=h*l2-k*u3;
 if(D<=0n){if(h*u2-k*l3>=0n)throw Error("log sign");continue}
 let lower=0n;
 for(let iteration=0;iteration<3;iteration++){
  const C=5n*k-lower;
  const can=s=>{
   const n=k-s-1n;if(n<=0n)return true;
   const b=3n*s+1n<n?3n*s+1n:n,a=n/b,r=n%b;
   if(a>=200n){if(18n*D*F[200]<C*S)throw Error("cut");return false}
   const w=(b-r)*F[Number(a)]+r*F[Number(a+1n)];
   const wl=(b-r)*G[Number(a)]+r*G[Number(a+1n)];
   return 18n*D*w<C*S && 18n*D*wl<C*u2;
  };
  let l=lower,r=k-1n;
  while(l<r){const j=(l+r)>>1n;if(can(j))r=j;else l=j+1n}
  lower=l;
 }
 if(best===null||lower<best)best=lower;
 count++;
}
if(count!==447||best!==44967144310771n)throw Error("unexpected result");
```
