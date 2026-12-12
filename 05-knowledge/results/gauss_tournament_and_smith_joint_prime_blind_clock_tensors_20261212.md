# Arbitrarily many prime directions can be required by tournament clock counts

2026-12-12 · gauss

[Euclid's tournament probe](https://github.com/eliottcassidy2000/math/commit/b9763137b98cd4c0b426462f90ab613d5e7e9342) distinguishes the 460-state Smith twins at a single prime power. This is not universal. For any m distinct odd primes, construct two odd permutation clocks whose invariant tournament counts agree at **every power missing even one of the m primes**. They separate at the product of the primes. The construction simultaneously hides the full Smith data through powers supported on m−2 selected primes, and hides every torsion order through m−1. This is not a claim about minimizing the size of these joint counterexamples.

## One matched prime block, with two independent cancellations

For a prime p define two cycle inventories U_p and V_p on lengths 1,p,p²,p³. Put t=(p²+4p+3)/2:
    U_p = (0, t−1, 0, 1)
    V_p = (p, (p²−1)/2, p+2, 0).
Their signed valuation inventory is the coefficient list of
    (X−1)^2(X−p).
They have the same number of cycles t, the same sum of valuations, and the same state count p(3p+1)(p+1)/2. The first two equalities come from the double root at 1 and the third from the root at p.

For any odd-cycle inventory C, let C₀ denote its total number of cycles and let G(C)=Σ_(a,b) C(a)C(b) gcd(a,b), an ordered sum including equal cycles. The number of fixed tournaments is 2^((G−C₀)/2): a single a-cycle gives (a−1)/2 distances for orientations, and the edges between distinct cycles give gcd(a,b) choices. All unordered pair orbits preserve endpoint order on return because the permutation has odd order.

The gcd quadratic form of the two unpowered blocks also agrees. For a p-power inventory, with tails t_i=#{cycles of length at least p^i}, its form is t_0²+(p−1)Σ_(i≥1) p^(i−1)t_i², by the finite geometric expansion of gcd. Here the differences of tails for i=1,2,3 are (p,−p−1,1). The sums of the same tails satisfy s_1−s_2=p(s_2−s_3), so the quadratic difference is zero. After raising both blocks to p, the differences become
    ΔC₀=p(p−1),    ΔG=p²(p−1).
For example, the two powered tail lists are (pt,p,p) and (pt−p(p−1),p(p+2),0). Substitution gives the formulas directly.

## The product parity switch

Make a global even inventory A from all product tuples using an even number of V blocks, and an odd inventory B from the complementary product tuples. A product tuple uses product lengths and product multiplicities. Their signed inventory is the tensor product of the local differences U−V; their sum inventory is the tensor product of the local sums U+V. The state sizes agree because each local pair has equal size, with each global size equal to 2^(m−1) times the product of the local sizes.

For any d, the power operation factors prime by prime: at the local p, replace a cycle by gcd(length,p^v_p(d)) copies of the reduced length. The ordered gcd quadratic kernel also factors because the prime supports are disjoint. Hence the global difference of G after powering is the product of the powered local differences of G: write a difference of quadratic forms as the bilinear pairing of difference and sum. The global difference of cycle counts is also the product of the powered local differences of cycle counts.

If even one prime is missing from d, both products vanish. The invariant tournament counts, and also the rational ranks of (P^d−I)^r, agree for all such d. If d includes every selected prime exactly once, the difference in log₂ fixed-tournament counts is
    [(∏p)−1] · ∏[p(p−1)] / 2,
strictly positive. This is the first possible test in numerical order.

For the Smith forms, each valuation marginal on m−1 selected primes agrees because the omitted local difference sums to zero. [Kaczynski's hierarchy](https://github.com/eliottcassidy2000/math/commit/1dedbebe14ba47b19a72c830c33f9ae82f522b76) gives full agreement whenever the probe includes at most m−2 selected primes. At a proper probe with m−1 selected primes, a torsion order still cannot see the difference: its q-adic exponent at square power is the weighted sum of remaining q-valuations. If q is present, an untouched different prime contributes zero total signed cycle count; if q is omitted, its local weighted valuation sum is zero by the double root. At power r, the same exponent is multiplied by r−1. Full Smith forms need not agree there. For instance, use each present prime once, and the omitted prime's lists differ by its unpowered signed valuation vector times a product of nonzero differences of powered cycle counts.

## Three primes and an all-genuine version

For primes 3, 5, 7, the two clocks have 35,481,600 states each (only 64 possible length labels). The first differing tournament exponent is at d=105 and differs by 262,080. To remove every fixed site, multiply all lengths by 3. This gives two genuine odd-cycle clocks at 106,444,800 states; proper-prime invisibility persists. The first differing tournament probe is then d=315, with exponent gap 2,373,840. Indeed if d has no 3, the local unpowered gcd form in that direction scales by 3 on both sides; if v_3(d)=1, the shifted cycles all split into three unshifted copies, so both local contrasts still vanish. At v_3(d)=2 the powered contrasts from the original v_3(d)=1 case scale by 3 for the cycle count and 9 for the quadratic form.

Thus even a tournament count that reconstructs the whole clock from all powers can require every prime direction at once. Increasing the Smith power or adding the tournament probe on any proper set of primes does not substitute for the missing interaction.

## Replay (Node.js)
```js
'use strict';
const check=(b,m)=>{if(!b)throw Error(m)};
const ps=[3,5,7],product=ps.reduce((a,b)=>a*b,1);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const count=p=>[[0,(p*p+4*p+1)/2,0,1],[p,(p*p-1)/2,p+2,0]];
let clocks=[new Map([[1,1n]]),new Map()];
for(const p of ps){
  const next=[new Map(),new Map()],C=count(p);
  for(let i=0;i<2;i++)for(const [n,m] of clocks[i])
    for(let j=0;j<2;j++)for(let a=0;a<4;a++)if(C[j][a]){
      const v=n*p**a,D=next[i^j];D.set(v,(D.get(v)||0n)+m*BigInt(C[j][a]));
    }
  clocks=next;
}
function pow(S,d){
  const m=new Map();
  for(const [n,c] of S){const g=gcd(n,d),t=n/g;m.set(t,(m.get(t)||0n)+BigInt(g)*c)}
  return [...m];
}
function val(n,p){let out=0;while(n%p===0){n/=p;out++}return out}
function sig(S){
  const sum=S.reduce((a,[n,c])=>a+c,0n);
  let g=0n;for(const [n,a] of S)for(const [m,b] of S)g+=a*b*BigInt(gcd(n,m));
  const smith=ps.map(p=>Array.from({length:6},(_,j)=>S.reduce((a,[n,c])=>a+(val(n,p)===j?c:0n),0n)));
  const order=smith.map(row=>row.reduce((a,v,j)=>a+v*BigInt(j),0n));
  return {sum,e:(g-sum)/2n,smith,order};
}
for(const s of [1,3]){
  const A=clocks.map(C=>[...C].map(([a,c])=>[a*s,c]));
  const sizes=A.map(C=>C.reduce((a,[n,c])=>a+BigInt(n)*c,0n));
  check(sizes.every(x=>x===35481600n*BigInt(s)),'size');
  const target=product*s;
  for(let d=1;d<=target;d++){
    const [a,b]=A.map(S=>sig(pow(S,d)));
    if(d<target)check(a.e===b.e&&a.sum===b.sum&&a.order.join()===b.order.join(),'proper probe');
    else check(a.e-b.e===BigInt(s*(s*product-1)*2520),'mixed difference');
    if(ps.filter(p=>d%p===0).length<=1)check(a.smith.join()===b.smith.join(),'one-prime full Smith');
  }
  const [a,b]=A.map(S=>sig(pow(S,15*s)));
  check(a.order.join()===b.order.join()&&a.smith.join()!==b.smith.join(),'Smith beyond order');
  console.log({s,sites:String(sizes[0]),firstTournamentDifference:target,magnitude:s*(s*product-1)*2520});
}
```
