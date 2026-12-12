# Squarefree heat moment lifts glue exactly over their prime marginals

The [prime-conductor physical lift](https://github.com/eliottcassidy2000/math/blob/a526394e96f229ff6ad87d93e9d0c41fdc611471/05-knowledge/results/exact_physical_heat_moment_character_lift_20261212.md) identifies the ramification digits missed by the folded Gauss-jet test. Heraclitus's [conductor 17·41 example](https://github.com/eliottcassidy2000/math/commit/1b3a22f3b2ed2cd560399f2956c57748e9fa39a3) shows that a mixed phase can be invisible at both component primes. The exact squarefree gluing law is that **there is no extra obstruction after reading the prime marginals**.

Let d>1 be odd and write U_d=(Z/d)^×/{±1}. Let w:U_d→Z be a prescribed signed phase-weight difference in multiplier coordinates, with sum zero. For p|d define its marginal M_p on U_(p^e), e=v_p(d), by summing w in each fiber of U_d→U_(p^e). Consider fixed blocks supported at this one reduced conductor d, with free common growing filter and matching ordinary size moments 0,…,R. Then:

**Gluing theorem.** The vector w admits a physical lift iff each M_p admits the corresponding one-conductor lift at p^e. For squarefree d every marginal condition is therefore exactly the prime character test when w is constant on signed doubling orbits. In particular every integral mixed phase with all prime-power marginals zero has a physical lift for every finite R. If w is constant on doubling orbits, those lifts give exact no-hold aliases.

## Proof

Use normalized odd multipliers coprime to d. Any common factor supported on primes of d in a physical construction can be stripped from the multipliers, and its effect on the output vector is just multiplication by that factor, which can also be implemented using extra copies. This reduces without loss to coprime multipliers. Necessity follows by keeping the same multipliers and shrinking original size d u to p^e u. The moments still match and the phase-weight vector becomes the marginal.

For sufficiency put x=(u−1)/2 and use all binomial-moment rows up to R and the signed class weighted rows (R≥1). Each allowed residue of x modulo d is a progression on which the vector column is an integer-valued polynomial of degree at most R. Its first R+1 columns generate the whole progression integrally by Newton differences. Thus as in the prime theorem the global question is membership in a finite integer lattice, checked over Z_ℓ for every prime ℓ. If ℓ∤d, the progression binomial matrix has determinant d^(R(R+1)/2), a unit. For any signed class put binomial-moment vector (w_r,0,…,0) on one representing progression. It produces weight w_r and the total moments sum to zero.

At a prime p|d, let e=v_p(d). CRT says the p-adic local column span permits an arbitrary virtual node u lying in a given unit residue modulo p^e, with an arbitrary independent unit label modulo d/p^e. Indeed positive odd integers in the requested residue mod d approximate the virtual node arbitrarily closely, and the finite local column span is closed. We may work with unsigned labels, assigning each signed target value w_r as w_r/2 on each of the two opposite unsigned classes; two is a unit at p. The unsigned marginal on each unit residue modulo p^e is then exactly half its signed marginal.

Start with a local lift of the marginal and symmetrize by u↦−u (including its residue) to obtain the required unsigned marginal. All zero moment constraints survive, since reflection multiplies each ordinary moment by a sign. Give its nodes any fixed complementary unit label, obtaining a first assignment with the correct marginal. The discrepancy between this assignment and the desired unsigned vector sums to zero within each fixed residue modulo p^e. In each such fiber choose one common p-adic virtual unit u. For each complementary residue label, put signed multiplicity equal to its discrepancy divided by u at this same node. These coefficients are p-integral. They correct exactly the phase-weight discrepancy and sum to zero at the common u, so every moment is unchanged. Hence the full target lies in the local span. Doing this at every p and combining the local lattice membership proves an integral lift. Positive and negative multiplicities separate into two physical signatures, with a common filter supplied by the lcm of the used multipliers.

## Finite examples and a negative control

At d=17·41, the product of quadratic signs gives vanishing marginals and admits all finite panels, as does every other centered orbit vector with both marginals zero. A vector that depends only on the 17 coordinate and agrees with its quadratic sign has marginal 40 times that sign at 17, and zero marginal at 41. Since 40 is a 17-adic unit, it has a lift through moment 8 but not moment 9 at its original amplitude. At moment 137 the exact minimum integer scaling of this same vector is 17^10. The mixed vector cannot repair that marginal by addition because its marginal is zero.

```js
const d=17*41, gcd=(a,b)=>b?gcd(b,a%b):a;
const chi=(p,a)=>Array.from({length:(p-1)/2},(_,i)=>(i+1)**2%p).includes(a%p)?1:-1;
function marginal(p,mixed){
  const out=Array((p-1)/2).fill(0);
  for(let r=1;r<d/2;r++)if(gcd(r,d)===1){
    const t=r%p, j=Math.min(t,p-t)-1;
    out[j]+=chi(17,r)*(mixed?chi(41,r):1);
    if(chi(17,2*r)!==chi(17,r)||chi(41,2*r)!==chi(41,r))throw Error("doubling");
  }
  return out;
}
for(const p of [17,41])if(marginal(p,true).some(Boolean))throw Error("mixed");
if(marginal(41,false).some(Boolean))throw Error("41");
if(marginal(17,false).some((x,i)=>x!==40*chi(17,i+1)))throw Error("17");
```

This result optimizes no mass or filter. For nonsquarefree d it is an exact reduction to prime-power local problems, not a formula for each wild prime-power character.
