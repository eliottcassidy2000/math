# A reflection-versus-size tradeoff for seven octahedral slots

Write O(n)=(2n³+n)/3. The following are congruence results at **every** modulus M, with all indices positive, all divisible by 3, and all O_ε(M^(α+ε)):

| Forced symmetric pairs | Free singleton slots | α |
|---:|---:|---:|
| 0 | 7 | [9/19](pollock_octa_seven_unpaired_nine_nineteenths_20261210.md) |
| 1 | 5 | **1/2** |
| 2, at the same center | 3 | **4/7** |

The centers in the two new rows are chosen before the target. For comparison the [three-pair fixed-center theorem](pollock_octa_seven_one_center_short_box_20261210.md) gives 5/8 (without the additional all-indices-divisible-by-3 restriction). These are constructive upper bounds for modular box size, not optimality claims or proofs of integer coverage.

Choose a positive integer a>H, coprime to 6M, within O(4^ω(6M)) of H+1 by the elementary interval inclusion–exclusion sieve. Use pairs with indices 3(a±u), 1≤u≤H, and singleton indices 3x, 1≤x≤H. The variable parts are

    Q(u) = 108 a u²,          F(x) = O(3x)=18x³+x.

Indeed O(3(a+u))+O(3(a−u))=2O(3a)+108a u². Absorb one copy of the constant 2O(3a) for each forced pair in the target.

## 1. Complete mass survives mixed terms

For p in {2,3}, F is a permutation at every power, so every nontrivial primitive complete mixed product is zero and the normalized local density is exactly one. For p≥5 the quadratic coefficient is a unit, so the primitive complete quadratic sum has absolute value p^(e/2). The [complete cubic bound](pollock_octa_seven_unpaired_nine_nineteenths_20261210.md#1-complete-local-mass) gives at most 2p^(e/2) for each F. Thus the absolute complete-denominator tail is O(Σ_(d>Z)C^ω(d) d^(1−D/2)), where D is the number of actual independent variables, six for one pair, five for two. It tends to zero uniformly in M.

The complete local densities are uniformly bounded below. At p≥5, the primitive p-level bound incurs a summably small normalized error O(p^(1−D/2)), while singular base tuples require all Q variables zero and all cubic derivatives zero, at most 2^5 tuples. Nonsingular tuples lift with the normalized weight unchanged. At small p, one pair has five cubic variables, whose nonsingular image sums fill F_p by the same Cauchy–Davenport argument as in the unpaired proof (at p=5 use the explicit images 0,1,4); we can set the Q variable to zero. For two pairs, set all cubic parameters zero mod p (F'(0)=1), and use the fact that two squares sum to every field element, by intersection of two sets of size (p+1)/2. This proves positivity of the product for all targets.

## 2. The quadratic partner has the same short second moment

For d>H we use

    #{1≤u,v≤H : Q(u)=Q(v) mod d} ≪_η H d^η.

Because gcd(a,d)=1, reduce to u²=v² mod d'=d/gcd(d,108), with d'≥d/108. At p^e||d', a collision has the following tag j=min(v_p(v),floor(e/2)). Both u,v are 0 mod p^j. For fixed v the number of possible u classes mod p^e with that tag is O(p^j): if 2j<e and the target is nonzero, reduce to a unit square after division, with at most two odd-prime roots or four at 2, and account for at most p^j lifts. If the target is zero, the solutions are multiples of p^ceil(e/2), exactly p^floor(e/2) classes. The same tags work when e is odd and j=floor(e/2) with either target regime.

Combine the tags into v₀=∏p^j. If v₀≤H there are O(H/v₀) possible second inputs, and O(C^ω(d')v₀) first residue classes; each class occurs O(1) times in the box since d'>H/108. If v₀>H both inputs lie in the zero class of v₀, which costs at most one choice each on any integer interval of H consecutive points. Sum the few divisor tag vectors to get the bound. This is the quadratic version of the two-marked-input cubic collision argument. Orthogonality gives Σ_(a mod d)|S_Q(d,a)|² ≪_η d^(1+η) H, and the cited cubic collision gives the same for S_F. A mixed pair of factors is therefore also bounded by this quantity via Cauchy–Schwarz.

## 3. Spend the second moments where they save the most

Use reduced denominators d in the usual Fourier count, before division by M. For d≤Z fixed, periodic approximation gives the positive complete main term of order H^D, up to the uniformly small tail and O_Z(H^(D−1)). For Z<d≤H^(2/3), both periodic sums are O(C^ω(d) H/√d), so this range is bounded by the complete absolute tail.

In H^(2/3)<d≤H use |S_F|≪_η H^(1+η)d^(−1/4), by cubic Weyl. For Q use |S_Q|≪ H/√d+√d log(2d)≪H d^(−1/2)log(2d) by quadratic completion. Here every complete quadratic sum with an added linear term is O(√d): squaring and summing the difference variable gives a bound √(d gcd(d,216a)), and gcd(d,216a) is bounded. The incomplete transform has norm O(d log(2d)), as follows by a geometric sum. The product saves d^(−7/4) in either row, since each pair contributes 1/2 and each singleton 1/4, with 2·pairs+singletons=7. Summing over a and divisors gives at most H^(D+o(1)−1/2), negligible.

For H<d≤M take H≥M^(1/2), as allowed in both rows. The reduced cubic denominator is within an absolute factor of d, and |S_F|≪_η H^(3/4+η) since d≤H². In the one-pair row use the quadratic second moment and *one* cubic second moment by Cauchy–Schwarz, then spend Weyl on the other four cubics. In the two-pair row use *both* quadratic factors in the second moment, spending Weyl on the three cubic ones. The errors before division by M are respectively

    one pair:   O_η(M^(1+O(η)) H^(4+O(η)))       versus H⁶,
    two pairs:  O_η(M^(1+O(η)) H^(13/4+O(η)))    versus H⁵.

Thus H=M^(1/2+δ) and H=M^(4/7+δ) succeed for any fixed small δ>0, choosing η smaller. This also bounds the ordered mixed counts below by a constant times H^D/M uniformly. For finitely many bounded M use a complete positive parameter range and the local existence already proved. The theorem follows.

## Arithmetic replay and archive controls

The replay checks the actual pair identity and counts quadratic collisions below and above the square-root window. These finite checks test the setup, not the asymptotic comparison.

~~~js
const O=n=>(2n*n*n*n+n)/3n;
let checked=0;
for(const H of [16,31,48]){
  const a=BigInt(H+1);
  for(let u=1n;u<=H;u++){
    if(O(3n*(a+u))+O(3n*(a-u))!==2n*O(3n*a)+108n*a*u*u)throw Error("reflection");
  }
  for(const d of [81,125,216,729,1536,6561]){
    const p=[...new Array(H)].map((_,j)=>(j+1)**2%d);
    const counts=new Map();
    p.forEach(x=>counts.set(x,1+(counts.get(x)??0)));
    const direct=p.reduce((n,b)=>n+p.filter(x=>x===b).length,0);
    const grouped=[...counts.values()].reduce((n,k)=>n+k*k,0);
    if(grouped!==direct)throw Error("collision census");
    checked+=direct;
  }
}
console.log(checked,"quadratic collisions checked");
~~~

- The [exact behavior quotients](https://github.com/eliottcassidy2000/math/commit/f05a20ab162d9aa29bf096e80b473bf58d9c1efa) suggest retaining exactly the local tags that survive a coarse quotient. Both square inputs are retained below the square-root scale.
- The [Moore address leakage audit](https://github.com/eliottcassidy2000/math/commit/21d334f01531a1b733bcc6bc6749084fdc8eafaf) separates the precise characters behind a global floor. Here the two moment slots are assigned to different factors in the two rows.
- The [split-prime Pascal-row criterion](https://github.com/eliottcassidy2000/math/commit/900f346fc4ea3d90251e301c7041770281e63143) suggests exhausting the exact low-frequency spectrum before estimating a tail. The mixed complete lower bound is kept separate from the varying high-frequency allocation.
