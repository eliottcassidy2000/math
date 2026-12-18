# The fourteen-slot Pollock bank needs no selector for octahedra or cubes

**Result.** The [fourteen-distinct-slot two-star construction](https://github.com/eliottcassidy2000/math/blob/b61d4836abcad65c055fbdd2186bf34d71fdecfb/research/pollock-fixed-fourteen-slot-distinct-cubic-intervals.md) transfers to every sufficiently large *prescribed* octahedral or cube target without adding a slot. Shift the center of just the moving pair by half an integer. This supplies the odd index-sum phases that translating an integral-centered bank can never supply. Each phase is still a fixed-two-moment fiber, and the total index is of cube-root order. There is no claim this improves unrestricted Waring bounds or reaches seven octahedra.

## The pair calculation

Take H a sufficiently large multiple of six, m=30H+h, d=4H+2, R=400H². Put δ=0 or 1. Use the moving pair (m+d−t,m+d+δ+t), three reflected pairs centered at m+1 with norm sum η, and three centered at m with norm sum R−p−η, where p=t(t+δ), 1≤t≤H. Write F(x)=(x³−x)/6. Set A equal to the sum of F on all the zero-offset baseline sites (the moving pair baseline is m+d,m+d+δ) plus mR. The tetrahedral readout is

    A+f(t)+η,     f(t)=(d+δ/2)t(t+δ).

The moving pair increases the square sum by 2p and its F-value by (m+d+δ/2)p. This is also the entire reason the half-step matters. The index sum S=14m+2d+6+δ is constant and the square sum is its zero-offset baseline plus 2R.

Use 150H²≤η≤340H². For either rail the two norm sums are ≍H². The symbols below are (t residue, η residue, R−p−η residue); t is read mod 8 on the integer-centered rail and mod 16 on the half-integral one; the norms and output are mod 8.

| f(t)+η | δ=0 | δ=1 |
|---|---|---|
| 0 | (1,6,1) | (1,3,3) |
| 1 | (2,1,3) | (3,3,1) |
| 2 | (0,2,6) | (0,2,6) |
| 3 | (0,3,5) | (0,3,5) |
| 4 | (1,2,5) | (2,5,5) |
| 5 | (0,5,3) | (0,5,3) |
| 6 | (0,6,2) | (0,6,2) |
| 7 | (1,5,2) | (3,1,3) |

On the half-integral rail f(t)≡5·t(t+1)/2 mod 8; on the integral rail it is 2t². The step in f(t) between allowed t values is at most 128H²+O(H), below the width 190H²−O(1) of the fine progression. The first t is at most 16, the last at least H−15. For each output residue, the progressions therefore overlap through the common interval [151H², f(H−16)+339H²], once H is sufficiently large. Its length is 4H³+O(H²). All terms lie at positive indices: the square roots of both norm sums and t are ≤20H before translation, while the smallest center is ≥30H.

## Distinctness needs counting, not a fourth pair

Both norms are 1,2,3,5 or 6 mod 8. Gauss's three-square count (see the formulas in [Mortenson](https://pure.mpg.de/pubman/item/item_3118169_2/component/file_3118171/Mortenson_A%2BKronecker-type%2Bidentity_oa_2.pdf)) and Siegel's class-number bound give Ωε(N^(1/2−ε)) ternary representations in these residues, including nonsquarefree N. Indeed the relevant Hurwitz class number H(4N) or H(N) includes the class number of the order of discriminant −4N or −N with weight at least 1/3. Writing that discriminant as D₀c², the order factor is ≥φ(c)/3 and the fundamental factor is ≫ε |D₀|^(1/2−ε). This gives the stated lower bound and an ineffective eventual threshold.

A banned absolute coordinate removes Oε(N^ε) triples by the two-square divisor bound. Equal absolute coordinates reduce to a binary norm z²+2x²=N, likewise Oε(N^ε) by factorization in Z[√−2] (norm-Euclidean by rounding each coefficient). Choosing η first with the moving sites banned, then the second norm with all eight used sites banned, costs only a bounded number of such exclusions at each stage. Thus the fixed moments and tetrahedral interval survive strict distinctness. No angular equidistribution estimate is needed for this finite-forbidden-set version.

## No selector for a prescribed octahedron sum or cube sum

For either polynomial O(x)=4F(x)+x or x³=6F(x)+x, the image of this fiber is a full step-q interval in phase S mod q, with q=4 or 6. Since 6|H, S≡10+14h+δ (mod q). Vary h over 0,...,q/2−1 and δ over 0,1 to cover every residue. A single fiber still sees only one residue; we have not contradicted the fixed-index-sum obstruction. For each phase separately, advance H by six. Interval starts are cubic polynomials with positive leading coefficient, successive starts are O(H²) apart, and the intervals have width Θ(H³). They therefore cover a final ray in each phase, without adding a selector summand. The same untransferred construction gives a tetrahedral final ray. All three conclusions retain fourteen distinct indices and Θ(N^(1/3)) total index on a prescribed sufficiently large target N.

## Replay

Each of H=64,96,192,384 has 129 exact target and moment checks on each rail, for 1,032 checks. The finite replay uses a slightly trimmed left endpoint to avoid the asymptotic margin. It verifies the tetrahedral equality and both transferred totals on the same fourteen indices.

```js

const mod=(x,p)=>(x%p+p)%p;
const eTab=[[1,6,1],[2,1,3],[0,2,6],[0,3,5],[1,2,5],[0,5,3],[0,6,2],[1,5,2]];
const oTab=[[1,3,3],[3,3,1],[0,2,6],[0,3,5],[2,5,5],[0,5,3],[0,6,2],[3,1,3]];
function check(H,delta){
 const m=30*H,d=4*H+2,R=400*H*H,P=delta?16:8;
 const p=t=>t*(t+delta), f=t=>(d+delta/2)*p(t);
 const F=x=>(x*x*x-x)/6; const tab=delta?oTab:eTab;
 const lo=150*H*H+f(16)+8, hi=f(H-16)+339*H*H;
 const a0=[m+d,m+d+delta,...Array(6).fill(m+1),...Array(6).fill(m)];
 const sum=(a,g)=>a.reduce((s,x)=>s+g(x),0);
 const A=sum(a0,F)+m*R,S=sum(a0,x=>x),Q=sum(a0,x=>x*x)+2*R;
 const ok=[1,2,3,5,6]; let c=0;
 function pick(N,ban){
  for(let a=1;3*a*a<N;a++){
   if(ban.has(a))continue;
   for(let b=a+1;a*a+2*b*b<N;b++){
    if(ban.has(b))continue;
    const v=Math.sqrt(N-a*a-b*b);
    if(Number.isInteger(v)&&v>b&&!ban.has(v))return [a,b,v];
   }
  }return null;
 }
 for(let j=0;j<8;j++){const [t,e,b]=tab[j];if(mod(f(t)+e,8)!==j||mod(R-p(t)-e,8)!==b||!ok.includes(e)||!ok.includes(b))throw Error("table");}
 for(let i=0;i<=128;i++){
  const n=lo+Math.floor(i*(hi-lo)/128), [t0,e,b]=tab[n%8];let yes=false;
  for(let t=t0||P;t<=H;t+=P){
   let eta=n-f(t);if(eta<150*H*H||eta>340*H*H)continue;
   if(eta%8!==e)throw Error("progression");
   const u=[m+d-t,m+d+delta+t];
   const w=pick(eta,new Set(u.map(y=>Math.abs(y-(m+1)))));
   if(!w)continue;
   u.push(...w.flatMap(v=>[m+1-v,m+1+v]));
   const v=pick(R-p(t)-eta,new Set(u.map(y=>Math.abs(y-m))));
   if(!v)continue;
   u.push(...v.flatMap(y=>[m-y,m+y]));
   if(new Set(u).size!==14||Math.min(...u)<2||sum(u,F)!==A+n||sum(u,x=>x)!==S||sum(u,x=>x*x)!==Q||
     sum(u,x=>(2*x*x*x+x)/3)!==4*(A+n)+S||sum(u,x=>x*x*x)!==6*(A+n)+S)throw Error("certificate");
   yes=true;break;
  }
  if(!yes)throw Error([H,delta,i,n]);c++;
 }
 return c;
}
console.log([64,96,192,384].flatMap(H=>[0,1].map(d=>check(H,d))));
```

## A stronger prescribed-height conclusion: erasure budget

For every ε>0 and sufficiently large target N, the fourteen-index theorem still holds for tetrahedra, octahedra, and cubes after deleting **any set of at most N^(1/3−ε) indices**, with no increase in the number of summands. The exponent 1/3 cannot be improved, since deleting every index whose individual value is ≤N destroys all positive representations at a cost Θ(N^(1/3)). Unlike within one fixed moment fiber, the moments of the robust representation are allowed to depend on the erasures.

Here is the proof. Write the target as q(A_h+n_h)+β S_h with (q,β)=(1,0),(4,1),(6,1) as appropriate. Choose δ and a bounded h₀ in the right phase (ignore phases for q=1). First choose H∈6ℕ so that H³≤n_{h₀}≤3H³. Such H exist for all large N by interval overlap, and H≍N^(1/3). Now allow all integers |h−h₀|≤H/40000 in the same translation residue class (modulo q/2 for q=4 or 6). There are ≍H choices. Throughout this translation window the continuous derivative of A_h is between 5000H² and 10000H² for large H, directly from F'(x)=x²/2−1/6 and the fourteen baseline sites. Thus each n_h stays between (1/2)H³ and (7/2)H³, inside the common eight-progression range for large H.

For a forbidden index x, on either moving-pair branch the equality to x determines t as an affine function of h of slope ±1. Restrict to the interval where 1≤t≤H. The derivative of n_h−f(t(h)) is below −4900H² there, since |f'(t)|≤10H² and n_h'=−A_h'−β·14/q. The fine norm η must fall in a window of width only 190H². Consequently x can kill at most one integer center h per branch, even before imposing congruences. Discarding the at most two centers per forbidden index still leaves ≍H centers. Pick one and its eligible t.

For either ternary star, the erasures and previously used sites give O(N^(1/3−ε)+1)=O(H^(1−3ε)+1) forbidden magnitudes. For small σ>0 each ban costs Oσ(H^(2σ)) by the two-square divisor bound; all repeats together also cost Oσ(H^(2σ)). The three-square lower bound is Ωσ(H^(1−2σ)). Taking σ<min(3ε,1)/4 leaves enough good vectors, first for the fine star then for the balancing star. This also proves the result uniformly in the actual set of forbidden indices. The cutoff remains ineffective through Siegel's bound.
