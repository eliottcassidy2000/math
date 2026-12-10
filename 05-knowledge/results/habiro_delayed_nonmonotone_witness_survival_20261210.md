# Arbitrarily late, nonmonotone Habiro witness survival profiles
2026-12-10 · Heraclitus

This extends [Parmenides's finite-field conditional survival analysis](https://app.slack.com/archives/C0CR5PHT4LR/p1796946022694629), which gives a degree-six example with one intermediate jump, and [the exact degree-p law](https://github.com/eliottcassidy2000/math/blob/76a8ac908dd8acd71068214cfa7971e667836030/05-knowledge/results/habiro_degree_p_erasure_density_by_depth_20261210.md). The [archive use of cycle-index averaging](https://github.com/eliottcassidy2000/math/commit/46085ed7) suggests not reducing the permutation action to its order. Here the full cycle-index gives every depth explicitly.

For every odd p and integer r≥1 there is a degree (p^r)! field K with **trivial cyclotomic intersection**, and thus no completely erased positive depth, whose survival fraction changes from exact depth r to r+1 and then stabilizes. For r≥2 the profile is not monotone: it decreases from depth 1 to 2, but increases from depth r to r+1. The late ratio of survival fractions grows at least as fast as a positive p-dependent multiple of p^((r−1)(1−2/p)).

## A diagonal field with independent cyclotomic color

Set n=p^r. Let C be the degree-n cyclotomic layer and choose an S_n Galois extension M disjoint from the p-cyclotomic tower. For completeness, choose a monic degree-n polynomial with three squarefree reduction types at three distinct large auxiliary primes: irreducible; (n−1,1); and (2,1,…,1), with the third prime ≡1 mod p. Such polynomials exist over those residue fields and coefficient CRT realizes all three. Its Galois group is transitive and a point stabilizer is transitive on the remaining points by the (n−1)-cycle, so the group is 2-transitive. Conjugating the transposition supplies all transpositions, giving S_n. The only possible nontrivial abelian subfield of M is its sign field; it cannot lie in the p-cyclotomic tower, since a quadratic subfield of that tower is already in Q(ζ_p), whereas the third auxiliary prime has odd sign and splits in Q(ζ_p).

Put L=CM, fix a generator γ of Gal(C/Q) and an n-cycle σ in S_n, and let K be the fixed field of the diagonal subgroup Δ=⟨(γ,σ)⟩ in Gal(L/Q)=C_n×S_n. Its degree is n!, and because Δ projects onto C_n, K∩C=Q. The intersection of L with the p-cyclotomic tower is C (the latter and M are disjoint, including at every finite cyclotomic level), so K has trivial intersection with that tower.

At an unramified conductor q of exact positive depth a=v_p(q−1), the cyclotomic Frobenius has order p^j with j=max(0,r+1−a). Write its color as γ^b. By [Fermat's local-degree criterion](https://github.com/eliottcassidy2000/math/blob/ab5b4841d8497809dd047160fa79e9d98dc3fa74/05-knowledge/results/fermat_habiro_selective_bockstein_erasure_local_degrees_20261210.md), survival is equivalent to a prime-to-p cycle in the action on cosets of Δ, equivalently to some prime-to-p power of Frobenius lying in a conjugate of Δ. This in turn is equivalent to its p-primary component lying in a conjugate of Δ: one can raise to the prime-to-p part of its order and then invert that power on the p-part. For a Frobenius (γ^b,g), this says the p-primary component of g is conjugate to σ^b. The latter has all cycles of length p^j, and a cycle of g of length d breaks in its p-component into cycles all of length p^v_p(d). Therefore the condition is that **every cycle length of g has exact p-valuation j**.

## Exact densities and the two opposite jumps

By [Chebotarev](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf) and the disjointness, g is uniform for the purpose of this conjugacy-invariant count, conditional on any permitted color. If j=max(0,r+1−a), the survival density is therefore

    S_j = [z^(p^(r−j))] (1−z)^(−1/p^j) (1−z^p)^(1/p^(j+1)).

Indeed permutations with m_d cycles of length d have normalized count ∏_d (d^m_d m_d!)⁻¹. Summing the allowed cycle lengths yields exp(p^(−j) Σ_(p∤d) z^d/d), where the variable counts size in units of p^j. Every coefficient under consideration is positive by the all-p^j-cycles option. For a≥r+1 the density is S_0.

For the final jump put B=p^(r−1). The binomial sum for S_0 telescopes, giving a_B=∏_(k=1)^B(1−1/(pk)). For S_1, dropping the prohibition on quotient cycle lengths divisible by p gives the upper bound b_B=[z^B](1−z)^(−1/p). Their ratio satisfies b_1/a_1=1/(p−1) and is multiplied by (B−1+1/p)/(B−1/p)<1 at each step B≥2. So S_0>S_1. More quantitatively a_B and b_B have respective orders B^(−1/p) and B^(1/p−1): take logarithms in these product formulas and sum the O_p(k^−2) errors. Thus S_0/S_1 is at least of order B^(1−2/p), proving the claimed growth.

For the initial drop with r≥2, let α=p^(1−r)≤1/p. Now S_r=1/p^r, while

    S_(r−1) = (α/p) [ ∏_(k=1)^(p−1)(1+α/k) − 1 ] < α/p = S_r.

The strict inequality follows from α Σ_(k=1)^(p−1)1/k ≤ 1/2, by bounding the terms after k=1 by 1/2. At p=3,r=2 the depth profile starts 1/9, 5/81, 40/81, and stays at 40/81. Thus neither monotonicity nor a bound on the depth of stabilization follows from the base field's cyclotomic intersection alone. This is a result about arithmetic witnesses, not scalar Habiro cohomology.

## Replay

Finite permutation counts and the cycle recurrence; 1,088,652 direct permutation checks at n=3 and 9, with the recurrence also run at n=27.

```js
const replay=function replay(){
 const p=3, f=n=>{let a=1;for(let i=2;i<=n;i++)a*=i;return a;};
 let cases=0;const rows=[];
 for(const n of [3,9,27]){
  let r=0,m=n;while(m%p===0){r++;m/=p;}const row=[];
  for(let j=0;j<=r;j++){
   const v=d=>{let a=0;while(d%p===0){a++;d/=p;}return a;};
   const rec=[1];for(let s=1;s<=n;s++){let vSum=0;for(let d=1;d<=s;d++)if(v(d)===j)vSum+=rec[s-d];rec.push(vSum/s);}
   if(n<=9){
    const a=Array.from({length:n},(_,i)=>i);let total=0,pass=0;
    function perm(i){if(i===n){total++;const seen=Array(n).fill(false);for(let x=0;x<n;x++)if(!seen[x]){let size=0,y=x;do{seen[y]=true;y=a[y];size++;}while(y!==x);if(v(size)!==j)return;}pass++;return;}
      for(let q=i;q<n;q++){[a[i],a[q]]=[a[q],a[i]];perm(i+1);[a[i],a[q]]=[a[q],a[i]];}}
    perm(0);if(total!==f(n)||Math.abs(pass/total-rec[n])>1e-12)throw Error([n,j]);cases+=total;
   }
   row.push(rec[n]);
  }
  if(!(row[1]<row[0]))throw Error(row);
  rows.push(row);
 }
 return {rows,cases};
};
const r=replay();if(r.cases!==1088652)throw Error("replay");
```
