# Arithmetic tensor geometry of a 6×6 grid of actual consecutive-prime folds

The [abstract-structures mixed-carry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/840930f34acbc3409603fb1ce906eb48e7a30f20/abstract-concepts/gilbreath-mixed-carry-matching-rank-and-actual-four-by-four-prime-grid.md) gives the forest and matching rule over fields and a 4×4 actual prime grid. We extend it in two ways: an exact weighted matching rule at every prime-power precision, and a 6×6 grid of 36 independently verified consecutive-prime quadruples.

## From field rank to arithmetic Smith lengths

On a fixed middle tape and fixed pre-apex comparison branches, the apex is H_ij=|a_i−b_j| in sorted transported boundary coordinates. Its adjacent mixed difference matrix D has entries −2 times the overlap length of the interval from a_i to a_(i+1) with that from b_j to b_(j+1). This is the exact signed mixed comparison; applying the two differences kills every additive one-end term.

The nonzero overlap graph is a bipartite forest (see the linked atlas). Each square minor of D consequently vanishes or is a single signed product along a matching. Conversely a matching of k edges induces a k×k minor with that nonzero determinant. For a prime ℓ, weight an edge by v_ℓ of its nonzero entry. If m_k(ℓ) is the minimum total weight of a size-k matching and m_0=0, then the k-th nonzero Smith factor has valuation exactly m_k−m_(k−1). Indeed the valuation of the gcd of the k-minors is their minimum valuation. This is the lattice extension of the field-rank test: zero-cost matchings read the field rank, but all low-cost matching layers are needed to reveal the integral response.

In particular modulo ℓ^h the minimum number of separable products after allowing arbitrary one-end additive terms is the number of Smith entries whose valuation is below h. The mixed-difference operator and summation of adjacent rows and columns show this is equivalent to factoring D. Smith reduction gives the upper bound. For the lower bound, the image of a matrix factoring through r free coordinates is a submodule of an r-generated module over Z/ℓ^h, hence needs at most r generators (lift the submodule to a free module, then use Smith form). The nonzero diagonal Smith entries give exactly that many generators for the actual image.

This is an arithmetic comparison with the relay path costs: here alternatives are *matchings*, and weights add across their independent edges. There is no cancellation because the forest prevents alternate perfect matchings in a minor. Thus a low-degree scalar shadow can agree while a whole tensor retains independent digits.

## Actual prime grid

For 0≤i,j<6 take half-gaps (2+6i,1,3+6j). The first primes are listed in row-major order:
```
2377 4153 7753 265333 132757 552397
2113 7333 132421 373213 1196521 694633
55021 98269 536533 1135969 3601753 643273
52321 84589 961201 5541037 4458697 1479301
1220437 444349 807817 5898637 40406329 29930449
1331857 1148773 1849513 2349433 5384713 24122017
```
From p₀ the other primes are p₀+2(2+6i), then that plus 2, then that plus 2(3+6j). Each list is consecutive by trial division on the entire integer span. All four residues are (1,5,7,1) modulo 12. The first comparisons are in the same named branches; the final comparison is intentionally allowed to switch. All 36 normalized apex squares are 1 mod 6. But D is 5×5, with −10 on its diagonal and −2 on its lower subdiagonal. Its exact Smith factors are (2,2,2,2,6250): shifted subdiagonal minors of sizes up to four have absolute values 2^k, every k-minor is divisible by 2^k, and the full determinant has absolute value 10^5.

Thus **five** mixed terms are necessary modulo 3 despite a constant square transcript. At ℓ=5, the four unit layers are detected at every precision, but the fifth first appears at modulus 5^6. The matrix has a final invariant factor of valuation five, not five unit-height defects. This is an exact example of different arithmetic precision readings from the same joint geometry.

```js
const starts=`
2377 4153 7753 265333 132757 552397
2113 7333 132421 373213 1196521 694633
55021 98269 536533 1135969 3601753 643273
52321 84589 961201 5541037 4458697 1479301
1220437 444349 807817 5898637 40406329 29930449
1331857 1148773 1849513 2349433 5384713 24122017
`.trim().split(/\n/).map(s=>s.split(/\s+/).map(Number));
function prime(n){if(n===2)return true;if(n<2||!(n%2))return false;
 for(let k=3;k*k<=n;k+=2)if(n%k===0)return false;return true;}
for(let i=0;i<6;i++)for(let j=0;j<6;j++){
 const a=starts[i][j],x=2+6*i,y=3+6*j;
 const p=[a,a+2*x,a+2*x+2,a+2*x+2+2*y],seen=[];
 for(let k=a;k<=p[3];k++)if(prime(k))seen.push(k);
 if(String(seen)!==String(p)||String(p.map(x=>x%12))!=="1,5,7,1")throw Error("prime grid");
 const h=Math.abs(Math.abs(x-1)-Math.abs(y-1));
 if(h%6!==1&&h%6!==5)throw Error("square transcript");
}
```

These are interior normalized prime-gap cones. They do not start at prime 2, do not refute Gilbreath, and do not bound its actual leading wall. They rigorously rule out a boundary argument that would infer separability or bounded mixed rank just from the common residue and square transcripts, even on genuine consecutive-prime data.
