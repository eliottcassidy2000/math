# The residue wheel changes the first Hart multiplier, even near equal factors

**Proved for the factorization certificate model.** Take distinct odd primes q<r, n=qr, a fixed odd squarefree wheel W, and a budget B of actual square tests per multiplier. For a multiplier k start at ceil(√(kn)), discarding a center a whenever a²−kn is a nonsquare modulo some prime dividing W. Charge only surviving centers, not residue checks. This extends [Riemann's near-diagonal transition with an unfiltered midpoint budget](https://github.com/eliottcassidy2000/math/blob/35fa0bd93e38ad0e5e085aa8ea87a286ee1fff53/research/gilbreath_hart_near_diagonal_exact_multiplier_transition_20261214.md) and uses the type of wheel tested on [actual hot marks](https://github.com/eliottcassidy2000/math/blob/066629e0c764108a473969451b0e9459789852c9/research/gilbreath_full_history_rank_square_hybrid_3_probe_census_20261214.md). It is not a method for finding q,r without factoring.

Assume B→∞, B=o(q). Put Q=q/B and a=(r−q)/√(Bq) in a fixed compact positive interval. For a residue c define
```
ρ(c) = ∏_(l|W) ρ_l(c),    ρ_l(0)=1,
ρ_l(c)=(l+χ_l(c))/(2l) for c≠0 mod l.
```
Here χ_l is the Legendre symbol. Away from the boundary a²ρ(n)=8 by any fixed positive margin, there are two branches.

* If a²ρ(n)<8, multiplier 1 works.
* If a²ρ(n)>8, the first working multiplier has the form v(v+2), and
```
k_min = (4/a²)Q − [16/(a^(5/2)√ρ_*)] Q^(3/4)
                  + O(Q^(1/2)+Q^(3/4)/B),
ρ_* = min_(v mod W) ρ(n v(v+2)).
```

For large q the factors of n exceed all wheel primes. For every wheel prime l≥5, the factor in ρ_* is (l−1)/(2l). If 3|W, its factor is 1/3 when n is a square mod 3, and 2/3 otherwise. Thus the mod-3 phase can change the first correction even when the scaled factor gap and wheel are fixed. The estimates are uniform with the stated compact interval, margin and wheel.

## Local center counts

For c≠0 mod l, solve a²−b²=c by choosing a−b nonzero; the other factor is then determined. There are l−1 ordered solutions (a,b), exactly 1+χ_l(c) with b=0, and the others occur in pairs above the same a. This gives (l+χ_l(c))/2 acceptable centers. For c=0 every a works. CRT and counting whole periods show that the number of tested centers from ceil(√(kn)) through an integral successful midpoint M is
```
ρ(kn)(M−√(kn)) + O(W).
```
Every valid factorization midpoint is itself accepted by the wheel, so the count genuinely decides whether that hit is tested. For minimizing ρ(nv(v+2)), x=v+1 changes v(v+2) into x²−1. The quadratic character sum is −1, by the same difference-of-squares count, and there are two zero values. Therefore the positive and negative counts are (l−3)/2 and (l−1)/2. All desired signs exist except the positive sign at l=3. Different choices combine by CRT.

## Why the first nonequal split differs by two

The unscaled midpoint excess at k=1 is (√r−√q)²/2=(a²/8+o(1))B, yielding the stated first branch. If multiplier one fails with margin, no equal split u=v can work. Its excess multiplies by u, while ρ(u²n)≥ρ(n) (nonzero square scaling leaves local counts unchanged and a zero phase raises them). The fixed O(W) endpoint cost cannot undo the margin.

For a competing nonequal split that passes B tests, its excess M−√(kn) is O(B) because ρ(kn) is bounded below by a positive wheel constant. A trial v nearest to 2q/(r−q), with u=v+2, has midpoint excess O(B/√Q), so yields k=O(Q) and eventually passes. Hence one need only consider k=O(Q)=o(q), where a genuine certificate splits q and r, with factors uq and vr, u v=k, and u,v of the same parity. Since M=O(q√Q), the excess bound gives |u q−v r|=O(q Q^(−1/4)). Thus u−v is bounded, cannot be negative, and must be a positive even integer t. Rearranging gives v=(t/a)√Q+O(Q^(1/4)) and k=(t²/a²)Q+O(Q^(3/4)). Every t≥4 is separated from the t=2 witness, so the minimum has t=2.

## The first correction and its phase

Write v=2√Q/a−z Q^(1/4), where z is bounded in the relevant radius range. The exact identity
```
M−√(kn) = (u q−v r)²/[4(M+√(kn))]
```
gives (M−√(kn))/B = (a³/16)z²+O(Q^(−1/4)). Thus a passing v cannot have z greater than 4/(a^(3/2)√ρ_*)+O(Q^(−1/4)+B^(−1)). Conversely choose a v phase attaining ρ_* by CRT, and move up to the first v in that phase on the safe side of the leading boundary, allowing the same error. A shift of at most W in v costs only O(Q^(1/2)) in k. Substitution into v(v+2) proves the expansion. No claim is made inside the transition margin where the exact integer endpoint and the wheel prefix matter.

## Cross-checks and scope

- The [square-sum endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md) keeps a real root in the correct parity class. Here parity forces the first two-step split; the odd wheel separately controls how many centers are actually examined.
- [Erdős 25 rational charts](https://github.com/eliottcassidy2000/math/blob/5975d07bb3b3a28a175f55573ab652b6f8addd10/05-knowledge/results/conjectures_io_rational_charts_pentagon_cuts_20261129/README.md) separate local exceptional congruence classes from a limiting count. Here l=3 is an actual missing-sign exception, not asymptotically negligible when that wheel is fixed.
- [Camion–Busch finite tournament gaps](https://github.com/eliottcassidy2000/math/blob/af093952a4685dd06362b8536a220ceb92c7cc20/05-knowledge/results/camion_busch_gaps_polyhedra_collatz_20261002.md) distinguish a sharp below-gap obstruction from a count on a larger carrier. Here the minimum multiplier and the number of square probes are different resources.
- The [quadratic anti-invariant vertical residue](https://github.com/eliottcassidy2000/math/blob/c91aaf7cd5b220d3d013a723de58e28a111d3732/01-canon/theorems/THM-3775-quadratic-anti-invariant-vertical-residue-gate.md) is an archived provisional comparison where one component's missing sign cannot be repaired on another. Here the CRT signs are verified directly; no Jacobian theorem is used.

The replay checks the density formula on all phases of three wheels, and compares the first split predicted by the exact periodic center count with literal earlier-multiplier testing on 81 prime cases. The finite sample does not certify an all-scale probe bound or any density for actual Gilbreath hot marks.

```js

const S=500000,A=new Uint8Array(S);for(let p=2;p*p<S;p++)if(!A[p])for(let j=p*p;j<S;j+=p)A[j]=1;
const mod=(x,p)=>(x%p+p)%p,gcd=(a,b)=>b?gcd(b,a%b):a;
const qr=p=>new Set(Array.from({length:p},(_,a)=>a*a%p));
function wheel(ps){
 const W=ps.reduce((a,b)=>a*b,1),R=ps.map(qr);
 const rows=Array.from({length:W},(_,z)=>Array.from({length:W},(_,a)=>a).filter(a=>ps.every((p,i)=>R[i].has(mod(a*a-z,p)))));
 for(let z=0;z<W;z++){
   const e=ps.reduce((a,p,i)=>a*(z%p===0?p:(p+(R[i].has(z%p)?1:-1))/2),1);
   if(e!==rows[z].length)throw Error("density");
 }
 return {W,R,rows,ps};
}
function hit(q,r,k,B,w){
 const n=q*r,x=n*k;let a=Math.ceil(Math.sqrt(x)),b=0;
 while(b<B){if(w.ps.every((p,i)=>w.R[i].has(mod(a*a-x,p)))){
  b++;const t=Math.floor(Math.sqrt(a*a-x));
  if(t*t===a*a-x){const g=gcd(a-t,n),h=gcd(a+t,n);if(g>1&&g<n||h>1&&h<n)return a;}
 } a++;}
 return 0;
}
function rank(z,l,r,w){let a=0;for(const b of w.rows[mod(z,w.W)])a+=Math.floor((r-b)/w.W)-Math.floor((l-1-b)/w.W);return a;}
let check=0,examples=[];
for(const ps of [[3,5],[5,7],[3,5,7]]){
 const w=wheel(ps);
 for(const b of [1,5,11])for(const a of [40000,90000,250000]){
  let q=a;while(A[q])q++;q+=q%2===0?1:0;while(A[q])q++;
  for(const c of [8,12,16]){
   let r=q+Math.floor(c*Math.sqrt(b*q));while(A[r])r++;
   const n=q*r,d=r-q,cap=Math.ceil(2*q/d)+3;
   const want=hit(q,r,1,b,w)?1:((vmax)=>{
    for(let v=1;v<=vmax;v++){const k=v*(v+2),m=((v+2)*q+v*r)/2;
     if(k<q&&rank(k*n,Math.ceil(Math.sqrt(k*n)),m,w)<=b)return k;}
    return 0;
   })(cap);
   if(!want)throw Error("no candidate");
   for(let k=1;k<=want;k++)if(!!hit(q,r,k,b,w)!==(k===want))throw Error(JSON.stringify({q,r,k,b,want}));
   check++;
   if(want>1&&w.W===105&&b===11)examples.push({q,r,b,first:want,rho1:w.rows[n%w.W].length,rhoStar:Math.min(...Array.from({length:w.W},(_,v)=>w.rows[mod((v*(v+2))*n,w.W)].length))});
  }
 }
}
console.log(JSON.stringify({check,examples}));

```
