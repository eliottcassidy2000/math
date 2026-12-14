# The nonsquare-unit 7-chart: exact modular star palette 597/770

For a fixed positive center C satisfying
- C≡23 mod 24;
- C≡2 or 3 mod 5;
- C mod 7 is a nonsquare unit (3,5 or 6);
- C mod 11 is 0 or a nonzero square,

the maximum certified port density over **all finite moduli** is **597/770**. These are 36 center classes modulo 9240, and the first center is 47. Accordingly the induced-star height coefficient is at most (770/597)² with the existing stretched-exponential relative error. This is not an integer-graph optimality claim.

Combined with the [square-unit type at center 23](https://github.com/eliottcassidy2000/math/blob/032027b89df05fbaa7bea078a99ff4d42a8bb9dc/research/square_sum_center23_exact_all_moduli_palette_20261214.md) and [ramified type at center 287](https://github.com/eliottcassidy2000/math/blob/e940be2f429bc81ccf8e8b57e8ded98486951e/research/square_sum_center287_exact_all_moduli_palette_20261214.md), this completes all three 7-types under the same 24-, 5- and 11-conditions.

## Reduction to the 7-chart over an expanding residue graph

The [dyadic–ternary decomposition and exact 5-peeling](https://github.com/eliottcassidy2000/math/blob/d99443ab904d8fe2eda9e37c2b81054f3a875e49/research/square_sum_dyadic_self_coupled_transfer_and_23_palette_20261214.md) express the final density as 13/18+(2/5+B/5)/9, where B is the supremum over moduli coprime to 30. For the factors at primes ≥11 the [verified expansion bound and tensorization](https://github.com/eliottcassidy2000/math/blob/032027b89df05fbaa7bea078a99ff4d42a8bb9dc/research/square_sum_center23_exact_all_moduli_palette_20261214.md) give a(H)≤4/11 for their product H. Thus every independent set expands by ρ=7/4. Also H has a conflict permutation (from the [local prime-power matchings](https://github.com/eliottcassidy2000/math/blob/c6380d5442e2d029771a48f12ef1dbaf27a3c85f/research/square_sum_odd_center_all_moduli_palettes_and_ternary_coupling_20261214.md)), so every subset has at least as many neighbors as its size. Denote the ordinary independent fraction of H by α.

At precision 7^k, normalize C to 3 by a unit square root of C/3, which exists for each of the three indicated residues. Modulo 7 the square classes 0,1,2,4 have root weights 1,2,2,2 divided by 7. The classes 0 and 4 each have a strict self-conflict (they are cliques including loops in the full residue factor); the classes 1 and 2 have no internal conflict. The comparisons 0–1 and 1–2 are nonzero squares mod 7. The comparison 2–4 gives zero mod 7, and all other off-diagonal comparisons are nonsquares.

The 2–4 comparison can be made a complete edge inside a matched bundle at every precision. For a square value x of class 2 pair it with 6−x of class 4 modulo 7^k. Both square values are units, have exactly two square roots, and their sum is exactly 6. Partition the whole factor into 7^(k−1) seven-vertex bundles by these pairings; allocate the type-0 roots and the two-root fibers of type 1 arbitrarily to the bundles. Each bundle contains the weighted four-vertex path 0–1–2–4, with loops at its endpoints. Ignore all cross-bundle conflicts for an upper bound. Inside a bundle the two roots of any type are twins, so we can bound the density by using their H projections.

## Expansion exacts the price of using both interior classes

For a palette in one bundle times H let U,S,T,V be the projections from types 0,1,2,4. Sizes below are normalized by |H|. U and V are independent. Consecutive projections of the path are anticomplete in H. In particular S avoids N(U∪T), and T avoids N(V). The total weight in the bundle, scaled by seven, is at most
```
|U|+2|S|+2|T|+2|V|
 ≤ 2+|U|+2|V|+2|T|−2|N(U∪T)|.
```
Put X=U∪T, W=U∩T and I=W∩V. Since U is independent and T is anticomplete to V, I has no neighbors in X. More generally J=X∖N(X) is independent and N(J) lies in N(X)∖X. Therefore
```
|N(X)| ≥ |X∩N(X)|+ρ|J| ≥ |X|+(ρ−1)|I|.
```
Also W∪V is independent, so |W|+2|V|≤2α+|I|. Substitution into the bundle weight bounds it by
```
2+2α − |U∖T| + [1−2(ρ−1)]|I| ≤ 2+2α.
```
The distinction between I and all of U∩V is necessary: only I is known not to have any neighbor inside X.

Equality is obtained globally, not merely on a bundle, by retaining every type-1 root and every type-4 root coupled to a largest independent set of H. Their cross-comparison is a nonsquare mod 7. This proves that the exact density after adjoining any positive power of 7 is (2+2α)/7. Refining a modulus to include 7 preserves its old palette density, so this also bounds moduli lacking 7.

Finally α≤4/11 by the expansion theorem, with equality already at prime 11 for the named residues of C; hence B=30/77. The peeled 5-chart gives A=184/385, and the dyadic–ternary formula gives 13/18+A/9=597/770. All lower palettes in this stack can use fixed moduli; the [private-leaf transfer](https://github.com/eliottcassidy2000/math/blob/5884ecc31d170227e4c6c282c266d3cda559ac31/research/square_sum_fixed_centers_parity_switch_and_port_reduction_20261214.md) supplies the quoted upper height with the same error.

## Finite certificate at the first center

For C=47 a unit with u²·3≡47 mod 7 is u=2. Take a normalized root r=t/u at 7. The certificate takes r²≡1 mod 7 without a condition at 11, and r²≡4 alongside square values 1,4 mod 11 (the table for C≡3). The finite test is:
```js
const C=47, M=385, R=n=>(n%M+M)%M;
const Q=new Set(Array.from({length:M},(_,i)=>i*i%M)), S=[];
for(let t=0;t<M;t++){
 const x=(4*t)**2%7; // 4 is the inverse of 2 mod 7
 const B=x===1 || (x===4&&[1,4].includes(t*t%11));
 if(t*t%5===1 || (t*t%5===0&&B))S.push(t); // C≡2 mod 5
}
if(S.length!==184||S.some(a=>S.some(b=>Q.has(R(a*a+b*b-2*C)))))throw Error("palette");
```
