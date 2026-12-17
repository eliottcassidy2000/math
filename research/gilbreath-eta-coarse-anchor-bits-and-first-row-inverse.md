# How many bits of an eta-square anchor are needed?

The [one-central-mark decoder](https://github.com/eliottcassidy2000/math/blob/5982db16688ec19353ca485f9abb842d379f3cc4/research/gilbreath-eta-central-density-one-square-root-pascal.md) keeps the exact value of a marked prime. It suffices to keep a coarse bin of that value. There is a separate exact inverse if the whole transformed first row is available. The two statements concern different readout models.

## Quantize the prime mark without losing the depth guarantee

For starts in [X,2X], fix B≥1 and t≤log₂X. In the same density-one regime of the source, the exact prime mark p_j can be replaced by its nearest multiple of a known dyadic bin length Δ comparable to
```
X / (K B t log X)
```
with K a sufficiently large absolute constant. If this expression is below one, use exact integer marks instead. For t as in the source (or its sparse-strip tradeoff), enlarge the absolute slack C in the depth by a constant. The decoding exceptional fraction stays O(1/B). For t of order log X and B slowly growing, the necessary mark itself can be sent in **log₂ B + 2 log₂ log X + O(1) bits**, not log₂ X bits.

Proof: let G be the maximum gap in the cone. Every positive-depth ordinary cell is between 0 and G, because absolute differences preserve that interval. Thus replacing S=2p_j by S'=2widehat p_j changes the row comparison by at most ΔG, with **no** extra Pascal amplification. The average of G over the prime starts is O(t log X): G≤span, and summing all spans counts each of the gaps O(t) times in a range of length O(X), divided by an order-X/log X number of starts by the prime number theorem. Markov gives G≤C₁ B t log X except for O(1/B) of starts. Meanwhile the source's error using S can be made ≤X/2 by the same depth statement with additional absolute slack. Choosing K large makes ΔG≤X/2 on the same retained cones. Since S'≥2X−Δ, the total error is strictly below S', and nearest-even rounding recovers all cells. For sparse anchor indices the proof applies unchanged with the source's independent bound for the pre-quantization error. There is no claim here that the bit count is optimal on actual primes.

## If the transformed first row is readable, a gap mark gives an exact inverse

For an increasing prime list let Y_i=24 DQ_i=p_(i+1)²−p_i². If one designated **ordinary gap** g_i is supplied, then the corresponding first-row observation gives
```
p_i = (Y_i/g_i − g_i)/2.
```
Every remaining squared prime is obtained by adding or subtracting sums of consecutive Y's, and the positive square root recovers the complete input and hence all deeper rows. This works at *any finite depth*, no curvature estimate or rounding, but **requires the entire transformed first row**. It does not replace the preceding decoder when only high rows are observed. On sliding cones whose designated gap stays in [X,3X], that particular indexed gap averages O(log X) by telescoping; except on O(1/B) of starts a fixed-width code for g_i/2 uses log₂ B+log₂ log X+O(1) bits. Thinking of this read as a tiny anchor is valid even when an entire cone must be later reconstructed.

Some mark is essential for this simple inverse: (23,29) and (37,41) are both actual consecutive prime pairs in [23,46] and both give 24 DQ=312, but their raw gaps are 6 and 4. The formula recovers 23 and 37 with the respective gap marks. A transformer that supplies only this value and the dyadic-sized interval cannot distinguish the inputs. No lower bound on longer-cone mark bits is claimed.

The [depth-ten translation audit](https://github.com/eliottcassidy2000/math/blob/d476da250e14194c366c4c68c5546429a5706032/research/gilbreath-four-exception-prefix-mod35-and-eta-apex-classification.md) retains a much cheaper residue mark on a special palette; it is not a uniform substitute. The [mod-6 lattice decoder](https://github.com/eliottcassidy2000/math/blob/e92fa6c88ca981aca68856697caf3e7888851c5a/research/gilbreath-eta-square-variation-binomial-decoder.md) prices rounding once scale is supplied. The [Witt return audit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1882cf39477e68f642437f05b67911587c8c238c/sources/project11-binary-tournament-unordered-shore-deletion-audit.md) is another instance of explicitly naming the extra observation that changes the inverse. No claim about the prime-2 wall or maximum prime gaps follows.

```js
const get=(a,b)=>(b*b-a*a);
const row=[47,53,59,61,67], Y=row.slice(1).map((v,i)=>get(row[i],v));
let mark=2,g=row[mark+1]-row[mark], v=(Y[mark]/g-g)/2, q=v*v;
const X=Array(row.length); X[mark]=q;
for(let j=mark+1;j<row.length;j++) X[j]=X[j-1]+Y[j-1];
for(let j=mark-1;j>=0;j--)X[j]=X[j+1]-Y[j];
if(X.map(Math.sqrt).join()!==row.join()||get(23,29)!==312||get(37,41)!==312)throw Error("inverse");
```
