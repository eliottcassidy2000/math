# Wild inertia suffices for the Tate splice, with one exact dyadic blind bit

**Proved.** Take a split Tate curve over a finite extension K of Q_p. Keep its prime-to-p paired Galois system with the cyclotomic line distinguished but no pointwise root labels. At coefficient p, it is enough to keep the paired Tate module **only on wild inertia**. These two pieces together recover the entire Tate parameter q. The p-primary Frobenius action is unnecessary. At finite precision over Q_p, wild inertia retains the full p-level square-orbit test for odd p; at p=2 it loses exactly one explicitly named unramified Kummer bit *before* imposing the square ambiguity.

The prime-to-p input is [Hadamard's exact ambiguity](https://github.com/eliottcassidy2000/math/blob/3e370b8beaefa74bcb2357021bb54444c4575f36/research/hadamard_unmarked_tame_tate_exact_ambiguity_20261214.md) and its [extension to residue Frobenius](https://github.com/eliottcassidy2000/math/commit/df70bd890130d166b40c7e4626f98c2c06ba4739). The odd-p finite digit formula for the full Galois module was obtained [independently here](https://github.com/eliottcassidy2000/math/commit/df64b813315251610721f8329d6ec0700780f055); the new points are that it already holds on **wild inertia alone**, the exact dyadic precision correction, and the all-level local-field statement.

## Restricting the Kummer class to wild inertia

The [Tate uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf) gives the upper-right Kummer cocycle of the period and the diagonal characters (χ,1) on p^j-torsion. A line and fixed-target Weil-pairing-preserving map has diagonal (a,a^(−1)). On any Galois subgroup its existence is exactly [q'] = a²[q] in the restricted Kummer cohomology, with an upper-right translation supplying the coboundary. Let I denote inertia and P wild inertia. Since I/P is pro-prime-to-p, H¹(I/P,μ_(p^j)^P)=0 by averaging on finite quotients of order prime to p. Inflation–restriction makes H¹(I,μ_(p^j))→H¹(P,μ_(p^j)) injective. Thus the only loss from using wild inertia instead of all of G_K is the unramified kernel
```
ker[H¹(G_K,μ_(p^j)) → H¹(P,μ_(p^j))]
 = H¹(G_K/I, μ_(p^j)^I).
```
A period class in this kernel has a p^j-th root in the maximal unramified extension (after the coboundary); its normalized valuation in K is therefore a multiple of p^j. This makes the valuation test exact even when the unit test has an unramified blind bit.

Over Q_p, cyclotomic p-power extensions are totally ramified. For odd p there are no nontrivial inertia-fixed p-power roots, so the finite kernel vanishes. For p=2 the fixed subgroup is precisely {±1}. Its unramified first cohomology has order two. The nontrivial Kummer class at level 2^j is
```
[5^(2^(j−1))] in Q₂^× / (Q₂^×)^(2^j).
```
Indeed √5 is an appropriate 2^j-th root and belongs to the unramified quadratic extension: (1+√5)/2 has polynomial X²−X−1 irreducible modulo 2. Frobenius negates √5. The class is nonzero either by inflation injectivity or because it is the nontrivial top digit of the unit 5-coordinate. This is a kernel calculation, not an assumption that an undetected sign can be chosen.

## Finite digit precision once joined to the tame system

Write m=v_K(q)>0 under the integral normalization and v=v_p(m). The full tame system forces m'/m=p^(2a) for some integer a, without any bound on m. A wild level p^j with j>v forces equal p-valuations of m,m', by the restricted valuation congruence m'≡a₀²m mod p^j. Thus it fixes m and also fixes the residue unit via the tame data. This depth is the least that separates the entire unbounded tame ambiguity class uniformly at the given q: for j≤v, replace m by p²m and adjust the Teichmüller unit by p²-Frobenius while leaving the principal unit fixed. The change is invisible at level p^j, even on the full Galois group. A supplied upper bound on v can save one level via [the separate tame parity test](https://github.com/eliottcassidy2000/abstract-structures/commit/0740a741dd5d3afeef3a81331c42af925c2798dd).

Over Q_p and j>v, take the following unit coordinates:
- Odd p: write the principal unit as (1+p)^c, c∈Z_p. Allowed squares after fixing m are precisely 1+p^(j−v)Z modulo p^j. Wild inertia therefore reads c **exactly** modulo p^min(j,j−v+v_p(c)).
- p=2: write the unit as (−1)^ε 5^c. The sign ε is read even on wild inertia at level 2. For j>v put λ=min(j,max(3,j−v)). The permitted squares are precisely 1+2^λ Z modulo 2^j. The unramified kernel sets the 5-coordinate precision to j−1, so the exact read is
```
ε intact;   c mod 2^min(j−1, λ+v₂(c)).
```
For the full Galois level replace j−1 by j. Square multiplication realizes every congruence in these formulas. Interpret the valuation of zero as infinity. At an odd thickness the contrast is especially simple: the full level reads j digits of c; wild inertia reads j−1, with no loss of sign. For example q and q·5^(2^(j−1)) have identical tame and level-2^j wild pairings for odd m and are separated by the full level-2^j module.

## The full wild tower over finite K

The wild inertia cyclotomic character on Z_p(1) has infinite image: cyclotomic p-power ramification indices are unbounded even after finite base change, while tame inertia can carry no infinite pro-p part. Hence Z_p(1)^P=0, so by inflation–restriction the restriction H¹(G_K,Z_p(1))→H¹(P,Z_p(1)) is injective. The canonical cyclotomic line is even intrinsic on the full wild Tate module: a vector transforming by χ must map to zero in the torsion-free trivial quotient. Thus the full wild module need not mark it separately. Comparison recovers a²[q]=[q'] over G_K in the p-adic Kummer completion. The valuations and the tame square ambiguity give m=m', as above; the equality a²m=m in Z_p then forces a²=1. Accordingly the p-completed classes agree, so all principal units agree (including p-power torsion). The tame residue-unit comparison recovers the Teichmüller unit once m is fixed. This determines q itself, but gives no global height estimate and is not an absolute-shtuka construction.

The older [pointwise tame rail atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/73df4c586f3762874a800d1dc340f65e0973c1f2/concepts/tate-thickness/2026-12-14-tame-oriented-pairing-recovers-m.md) fixes the rescaling at the start. This splice instead recovers the lost scale using a second coefficient direction; the dyadic kernel shows exactly how much a finite directional read loses.

**Replay.** 4,340 wild/full unit orbits, 73,360 allowed orbit values and 6,510 modular thickness comparisons, using exact arithmetic.

```js
let trials=0,orbits=0,thickness=0,seed=17;
const rnd=m=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>9)%m};
const vp=(n,p,cap)=>{let v=0;while(v<cap&&n%p===0){v++;n/=p;}return v;};
for(const p of [2,3,5,7])for(let j=1;j<=(p<5?6:4);j++){
 const N=p**j, U=Array.from({length:N},(_,i)=>i).filter(i=>i%p).map(i=>i*i%N);
 for(let a=0;a<j;a++)for(let t=0;t<35;t++){
  const m=p**a*(1+p*rnd(20)),x=rnd(N);
  const d=p===2?Math.min(j,Math.max(3,j-a)):j-a, w=vp(x,p,j);
  for(const wild of [false,true]){
   const cap=p===2&&wild?j-1:j,R=p**cap,L=p**Math.min(cap,d+w);
   const orbit=new Set(U.filter(u=>(u*m-m)%N===0).map(u=>u*x%R));
   if(orbit.size!==R/L||[...orbit].some(z=>(z-x)%L!==0))throw Error('orbit');
   orbits+=orbit.size;trials++;
  }
  for(const k of [0,1,2]){if(U.some(u=>(u*m-m*p**(2*k))%N===0)!==(k===0))throw Error('thickness');thickness++;}
 }
}
console.log({trials,orbits,thickness});
```
