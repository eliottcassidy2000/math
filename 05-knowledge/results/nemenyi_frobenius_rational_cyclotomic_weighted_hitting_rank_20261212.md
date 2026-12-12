# Rational cyclotomic Frobenius reads: an exact weighted hitting-set threshold

**Theorem.** Let D be a finite nonempty collection of positive extension degrees. Consider monic rational polynomials of equal rank whose roots are roots of unity, or all roots of unity multiplied by the same nonzero rational scalar. A read at d gives the multiset of d-th powers. If 1 belongs to D all ranks are distinguishable. Otherwise the first possible ambiguous rank is
```
min over prime hitting sets S for D of  2^(|S|−1) * product_(p in S) (p−1).
```
Here S must contain a prime divisor of every d in D. This differs from the [complex rank threshold](https://github.com/eliottcassidy2000/math/commit/8dcf2f9591f1387976f1d76ebe90ce920918661e) and the [minimal-field sharp-complex-rank calculation](https://github.com/eliottcassidy2000/math/commit/fc9f44137984c92870c193830fa1267fcb41019c): we fix rational coefficients, use complete cyclotomic orbits, and find the first rank without assuming it is the complex one. No descent is asserted.

## Proof: diagonalize the kernels, then use a mass bound

After dividing by the common rational scalar, a rational multiset is an integral combination of complete primitive-root orbits C_m, of mass φ(m). For coprime m,n write C_m C_n=C_(mn) via CRT. For a prime p let E_0=C_1 and let
```
E_e = C_(p^e) − φ(p^e) C_1,   e>0.
```
These are an integral triangular change of basis, with E_0 of mass one and E_e of mass zero for e>0. Take their tensor product over the finite set of primes involved in the two spectra and the reads.

The power read d acts coordinatewise. In the p coordinate put a=v_p(d). It fixes E_0, kills E_e for 1≤e≤a, and for e>a sends E_e to [φ(p^e)/φ(p^(e−a))] E_(e−a). The prime-to-p part just permutes each full orbit. Distinct surviving indices produce distinct output indices, including distinction from E_0. A signed difference lies in all the kernels precisely when each tensor term in its expansion has the following property: for each d, at least one positive coordinate lies at a level e≤v_p(d). In particular the set S of its positive coordinates is a prime hitting set.

Choose a nonzero tensor term of minimum number of positive coordinates, with set S. Take the marginal of the difference on S, summing out other coordinates with their orbit masses. All terms active outside S die; terms active in proper subsets of S were absent by minimality. The resulting difference is nonzero and is a tensor combination with zero mass in each single-coordinate marginal (summing over that coordinate with the others fixed). In the ordinary orbit basis pick a nonzero coefficient with all its levels e_p positive; any nonzero coefficient in the surviving E expansion appears unchanged at such a position.

Convert each entry to signed mass by multiplying by its orbit size. For each coordinate retain the chosen positive level as one bin and merge all other levels into the other bin. These marginals have zero sums in every direction, so the resulting 2^|S| cells are the parity signs of a common nonzero mass. The selected cell is unchanged and has magnitude at least the product of φ(p^e_p), hence at least the product of (p−1). Aggregating bins and taking marginals cannot increase total absolute mass. The original signed difference therefore has absolute mass at least 2^|S| times the product of (p−1). Since the two polynomials have equal rank, their rank is at least half this difference mass. This proves the lower bound.

For equality at any chosen hitting set, take the positive and negative parts of the tensor product of E_1 over p in S. It is killed by every d, and every sign block has magnitude exactly the product of (p−1) while there are 2^(|S|−1) blocks of each sign. This proves sharpness. As a check, D={6,10,15} first fails at rational normalized rank four; this does not contradict the [rank-two example over F₃](https://github.com/eliottcassidy2000/math/commit/f0d19cd58a483654c70b136d4c2649d34ce040af), since division by sqrt(3) need not preserve rational coefficients.

## Actual supersingular abelian spectra over square fields

For D={3,5,7}, the exact rank is **192**, with signed difference
```
24 C_3 + 12 C_5 + 8 C_7 + C_105
  − 48 C_1 − 6 C_15 − 4 C_21 − 2 C_35.
```
It is realized by two actual 96-dimensional abelian varieties over F_(419²), after multiplying all normalized roots by 419. More generally take any hitting set S containing an odd prime and a characteristic prime r≡−1 mod M, M=product S. For each m>2 dividing M, the Weil number rζ_m has field Q(ζ_m), no real places, and local degree two above r. By [Waterhouse, Chapter 2 (Honda–Tate)](https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf#page=8), the invariants at r are local degree times the slope 1/2, hence zero; other invariants are zero. Thus its full orbit occurs once in a simple abelian variety's characteristic polynomial. At m=1,2 the field is Q and the two nonzero invariants at the real place and at r are both 1/2, so those simple polynomials carry their single eigenvalue with multiplicity two. The orbit multiplicities at m=1,2 in our construction are even because S contains an odd prime. Products of these factors realize both sides with no further inflation. For 3,5,7 the prime 419 is −1 mod 105. This is an exact local square-field obstruction with genuine Weil eigenvalues and equal determinant; it does not produce two global companions of one sheaf.

## Exact small replay

```js
const phi=n=>{let v=n;for(let p=2;p<=n;p++)if(n%p===0&&[...Array(p-2)].every((_,i)=>p%(i+2)))v=v/p*(p-1);return v;};
const gcd=(a,b)=>b?gcd(b,a%b):a;
function test(D,P,rank){
 let a=new Map([[1,1]]);
 for(const p of P){let b=new Map;for(const [m,c] of a){b.set(m,-(p-1)*c);b.set(m*p,c);}a=b;}
 if([...a].reduce((s,[m,c])=>s+Math.max(0,c)*phi(m),0)!==rank)throw Error("rank");
 for(const d of D){const b=new Map;for(const [m,c] of a){const r=m/gcd(m,d);b.set(r,(b.get(r)||0)+c*phi(m)/phi(r));}if([...b.values()].some(Boolean))throw Error("power");}
 return [...a].sort((a,b)=>a[0]-b[0]);
}
test([6,10,15],[2,3],4);
test([3,5,7],[3,5,7],192);
test([9,125,49],[3,5,7],192);
```

The mass weighting is essential. An unweighted parity cube tracks which prime axes are killed, but rationality forces an entire primitive orbit, costing p−1 on each axis. This is a weighted version of the [ordered witness-budget principle](https://github.com/eliottcassidy2000/abstract-structures/blob/578b6533ea09fa216f0cac082b2dec910a0317a9/witness-budgets/ordered-witness-capacity.md): a read that forgets a label must still pay for the full fiber.
