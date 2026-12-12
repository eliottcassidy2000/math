# Two-digit tails and the exact unit-distance flip cube

**The pi question remains open in this note.** The geometric result is unconditional. It identifies why a direct Hadwiger–Nelson gadget built entirely out of the two permitted digits cannot work at decimal-power distances.

Write C for the compact set of base-10 fractions with digits in {0,1}. The eventual {6,7} hypothesis is exactly that the fractional part of 10^n*pi belongs to 2/3+C for some n. All later shifts then belong to it as well. Conversely that membership gives the hypothesized decimal tail. Irrationality only excludes an eventual single digit. Transcendence does not exclude the two-symbol model: e.g. 2/3 plus the sum of 10^(-j!) over j>=2 is Liouville, since its m-th truncation has denominator dividing 10^(m!) and tail less than 2*10^(-(m+1)!). The elementary counterexample has infinite irrationality exponent and so is not evidence for the pi hypothesis.

A finite irrationality exponent does restrict repetitions. If after n digits a block of period d agrees for L places with an infinite repetition, the candidate rational has denominator at most 10^n(10^d-1) and error less than 10^(-(n+L)). For any mu greater than the irrationality exponent, all sufficiently late such matches satisfy L < (mu-1)n+mu*d: compare with the lower bound q^(-mu), and the finitely many exceptional small denominators cannot approximate at arbitrarily large n. [Zeilberger–Zudilin](https://sites.math.rutgers.edu/~zeilberg/mamarim/mamarimhtml/pimeas.html) give a published exponent bound below 7.104 via Salikhov-type integrals. This is a bound on repeats, not a prohibition on binary words; [Bugeaud–Kim](https://arxiv.org/pdf/1510.00279) show how repeated factors yield rational approximations for specific word families. Merely specifying an alphabet leaves the arrangement of all factors free.

## The digit plane has no bent decimal-power edges

For every k>=1, any two points of C×C at distance 10^(-k) differ in exactly one coordinate digit at position k, with all other digits equal. The converse is immediate. Consequently retaining distance levels 1 through r gives, for each fixed tail past r, an entire 2r-dimensional Hamming cube. At one level the components are squares. None of these graphs has an odd cycle. Keeping all levels gives components indexed by finite-change classes of the two infinite bit strings; each component is bipartite by parity of the finitely many changed bits from a representative.

Proof: differences of C coordinates have signed digits in {-1,0,1}; a nonzero difference whose first digit is at level j has magnitude in [8/9,10/9]*10^(-j). The signed digit expansion is unique (at the first difference of two strings of signed digits the leading coefficient is at least one, while later changes sum to at most 2/9 of its scale). If a pair has distance 10^(-k), the first differing level is k: an earlier level is too long by the lower bound on one coordinate, while a later level is too short even with two. Both coordinates cannot begin at k, because sqrt(2)*8/9>1. Normalize by 10^(-k) and choose the sign and order so the leading coordinate x is positive and the other is y. If y is nonzero, its leading level relative to the normalized scale is l>=1, so |y| lies in [8/9,10/9]*10^(-l). The missing length u=1-x is also a signed-digit tail and
```
u = y²/(1+x),   1+x in [17/9,2].
```
Thus u/10^(-2l) lies in [32/81,100/153], strictly inside the signed-digit gap (1/9,8/9). That is impossible. So y=0, x=1, and uniqueness identifies the exact bit flip. Translation by 2/3 in either coordinate gives the same result for the {6,7} plane. An exact integer replay through six places used 531,441 pairs of signed coordinate differences and found precisely the 24 signed-axis vectors at the six distances:
```js
let D = [0];
for (let d = 1; d <= 6; d++) D = D.flatMap(x => [10*x-1,10*x,10*x+1]);
let hits = 0;
for (const x of D) for (const y of D) for (let k=0;k<6;k++) {
  if (x*x+y*y !== 100**k) continue;
  if (x*y || Math.abs(x+y)!==10**k) throw Error("bent edge");
  ++hits;
}
if (hits !== 24) throw Error("axis tally");
```

## Archive transfer and the gap in the pi argument

The [November flip-cover archive](https://github.com/eliottcassidy2000/math/blob/19d7ce819733dbf4025359ac3f6ba07a45d78098/05-knowledge/results/chanpak_hadwiger_planar_folds_20261122/LABEL-COVER.md) proves that labelled single flips toggle parity, while forgetting labels can create odd cycles. Here independent digit coordinates give the exact *unquotiented* flip geometry: Euclidean distance enforces the single flip, rather than merely representing an already selected adjacency. [De Grey, §4](https://arxiv.org/pdf/1804.02385#page=5) uses arrangements of interlocking spindle constraints, including rotated copies and non-axis contacts. A decimal-power gadget with all coordinates in the same digit plane cannot reproduce that method: it cannot even produce a triangle or an odd cycle. This does **not** rule out odd cycles at other distances or on a rotated union of digit planes, nor settle Hadwiger–Nelson.

The missing step for pi is an identity that forces a bent decimal-power contact *between points whose two coordinates are provably assembled from late allowed tails*. The orbit condition by itself supplies no such identity, and freely inserting trigonometric coordinates loses the digit condition. A useful next test is to look for independently proved relations among shifted tails, rather than to infer an exclusion from finite digit samples or from the bipartiteness of their allowed model.
