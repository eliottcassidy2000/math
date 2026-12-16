# Collatz: opposite wheels certify a marked first crossing

This extends the [same-address inverse-circle and Berggren clock](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf) rather than treating the tournament's size as proof of descent. A first coefficient crossing need not be assumed to give descent. The distinction is classical; see [Lagarias's account of Terras, Lemma 2.2 and Theorem C](https://web.williams.edu/Mathematics/sjmiller/public_html/1/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf).

## The largest carry fits an explicit mechanical profile

Use the odd-to-odd map x↦(3x+1)/2^a, where a is the exact valuation. For a block of j odd steps write S_i=a_1+…+a_i, S_0=0, and

    2^S_j y = 3^j x + C,    C=Σ_(i=0)^(j−1) 3^(j−1−i)2^S_i.

Suppose this is the first coefficient crossing: 2^S_i<3^i for 0<i<j while 2^S_j>3^j. Set α=log₂3, b_i=⌊iα⌋, and define

    A_j=Σ_(i=0)^(j−1)3^(j−1−i)2^b_i,
    H_j=⌊ A_j/(2^(b_j+1)−3^j) ⌋.

A failure of strict descent forces *both* 1≤x≤y≤H_j. In fact x≤C/(2^S_j−3^j), and substituting this maximum x in the affine map gives precisely the same bound on y. The mechanical index word S_i=b_i for i<j, S_j=b_j+1 is an actual nonempty 2-adic cylinder, so A_j and the smallest crossing denominator are jointly sharp as wordwise parameters. This does not say the smallest seed in that cylinder reaches the upper bound. It also does not require approximating α: generate b_i by comparing integer powers.

A stronger conditional bound holds when a prefix, suffix and S_j are specified. Their cumulative sums are fixed at 0,…,u and at j−v,…,j. In the middle replace each S_i in C by

    min(b_i, S_(j−v)−(j−v−i)).

This is the exact largest carry given an admissible end prescription. Every candidate obeys both bounds. Conversely the displayed pointwise maximum rises by at least one at each step and stays below the prefix ceiling; it joins from the fixed prefix with a positive jump and into the fixed suffix with a positive jump. Admissibility guarantees these inequalities at both ends. Take the floor of the improved maximum divided by 2^S_j−3^j. Thus a bad join can be screened out before choosing a middle path. This is a height calculation, not a conclusion from coherence of the composition.

## Use both ends of the square, in one marked frame

Take a prefix of u steps with carry C_u and exponent S_u; its exact valuations specify a single odd input residue mod 2^(S_u+1). Indeed 3^u x+C_u≡2^S_u mod 2^(S_u+1). Necessity is the identity above, and sufficiency follows by changing any one realizing input by 2^(S_u+1): the intermediate valuation tests are unchanged. Every such word has a realizing odd input by inductively lifting the congruence for each requested valuation. Dually, a suffix of v steps with carry K and total exponent L gives

    y ≡ 2^(−L) K mod 3^v

independently of everything preceding it. So a proof of strict descent in this whole first-crossing chart can use a literal 1/8-wedge: retain the two endpoint residues and intersect their Cartesian product with 1≤x≤y≤H (and optionally x>1). In the symmetric square [−H,H]² this is the positive ordered wedge; the actual Collatz map is not asserted to have all eight symmetries. If the intersection is empty, every realization descends. If 2^(S_u+1)>H and 3^v>H, the intersection contains at most one point. Both ends then certify the *same* potential exception, with no joining of unrelated lifts. A surviving point still needs an actual middle trajectory. This is why recording only the slope, or only the prefix triangle, is weaker than retaining a second, oppositely marked triangle. The two triangles glue along the one height frame; the resulting pentagonal check is a constraint layout, not an additional associativity identity or a theorem about a cubic Moore graph.

The number of odd steps inspected at either end need be at most 1+⌈log₂(max(2,H))⌉ and 1+⌈log₃(max(2,H))⌉ respectively, whenever the block is long enough; use a shorter chart whenever its actual valuation achieves the desired precision earlier. A standard lower bound for the nonzero linear form (b_j+1)log 2−j log 3 together with A_j≤j 3^(j−1) gives a polynomial in j for H_j, hence O(log j) odd steps at either end asymptotically. The exact bound H_j and the 27 example below do not use that theorem. There is no assertion that every positive address has a first coefficient crossing.

## The 27 chart

For j=37, the integer computation gives H_37=32. Use prefix (1,2,1,1) and suffix (2,2,4,3). The prefix gives x≡27 mod 64; the suffix gives y≡23 mod 81. These are incompatible with 1≤x≤y≤32. Thus all first crossings at 37 having these two end words descend, without reading their 29 middle valuations. The 27 trajectory is an instance, but the certificate used the chart, not its middle transcript.

```js
const carry=w=>{let S=0,C=0n;for(const a of w){C=3n*C+(1n<<BigInt(S));S+=a;}return [C,S];};
function cap(j){
 let E=1n,D=1n,C=0n;
 for(let i=1;i<=j;i++){C=3n*C+E;D*=3n;while(2n*E<=D)E*=2n;}
 return C/(2n*E-D);
}
const [C,S]=carry([1,2,1,1]),[K,L]=carry([2,2,4,3]);
if(cap(37)!==32n||(3n**4n*27n+C)%(1n<<BigInt(S+1))!==(1n<<BigInt(S))
 ||((1n<<BigInt(L))*23n-K)%81n!==0n)throw Error("chart");
```

## Archive transfers

- [Prime-layer necklace gluing](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923): the two moduli are not forced to agree as residues of one rotation; one applies to the input, the other to the output, then the height wedge joins them.
- [Guarded five-bit Zeckendorf tape edits](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209): explicit guards preserve which side of a local move the address came from. Here the guards are the exact valuations on the end cylinders.
- [Signed ternary Golay-centroid stabilizer](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265): do not quotient by independent signs if they change whether two observations can meet. In the present graph the sign of y−x is the target, not a gauge.

## Stronger 27 reads: five valuations, in two different layouts

The prefix (1,2,1) gives x≡27 mod 32. The suffix (4,3) gives y≡5 mod 9. The only possible positive input within H_37=32 is 27; no odd integer in [27,32] is 5 mod 9. So *three prefix and two suffix valuations* suffice at all S_37.

Alternatively, use only the suffix (4,2,2,4,3). It pins y≡23 mod 243. If S_37=59 the fixed-tail mechanical maximum above gives H=22: S_32=44, with the ceiling min(b_i,44−(32−i)) before index 32, and the remaining cumulative exponents fixed. If S_37≥60, the unconditional numerator A_37 and the larger denominator already give H≤5. Neither branch permits the positive endpoint residue 23. Thus five readings from one end alone also work, by spending the conditioned height bound instead of a source read. These are additive certificates about a known first crossing, not an algorithm to find a crossing for an arbitrary seed.
