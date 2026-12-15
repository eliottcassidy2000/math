# Two named partner clocks count toothpicks, and a four-vertex selector retains their Hamilton weights

## The actual three-state clock and the dyadic count

Use [the marked nine-clock excursion law](https://github.com/eliottcassidy2000/math/blob/f03d960be8f102ba4824e4b5216936c41bc34be7/research/paley-nine-mixed-excursion-exact-partner-return.md). Start at a mixed cell with named original partner j and take k further mixed switches before returning clean. Its terminal named partner has distribution uniform plus (−1/2)^k times (the atom at j minus uniform). This is exactly the k-step transition of the three-state clock which moves to either *other* label with equal probability. Equivalence here is of each terminal partner marginal, not equality of hidden mixed histories.

Run two independent copies of that three-state clock from *different* labels. Each round gives four equiprobable pairs of choices. The number D_k of paired histories whose terminal labels differ satisfies
```
D0=1,  D_(k+1)=3D_k+2(4^k−D_k)=D_k+2·4^k,
D_k=(2·4^k+1)/3.
```
Indeed an unequal pair has three unequal continuations while an equal pair has two. Thus D_k is exactly T(2^k), the [dyadic classical toothpick count](https://arxiv.org/html/1004.3036v2), by an explicit two-clock language. Starting at distinct labels is essential: equal starting labels give (2·4^k−2)/3 instead. This tracks precisely the boundary term, not a geometric map to toothpicks. For q colors, the same construction gives D_k=((q−1)·(q−1)^(2k)+1)/q and D_(k+1)=(q−1)^2D_k−(q−2), a family of finite two-port automata.

## Exactly one unmarked four-vertex selector up to relabeling

Start with the increasing tournament 0<1<2<3. Take the two possible reversals 02 and 13. The four outcomes are:
```
no flips: transitive, H=1;
02 only: directed triangle with a sink, H=3;
13 only: directed triangle with a source, H=3;
both: strongly connected, H=5.
```
Any four-class two-arc square contains its unique transitive corner. At that corner an adjacent arc flip is still transitive. Of the three remaining arcs, flipping 03 makes the directed cycle 0→1→2→3→0, unchanged if either chord is also flipped; any square using 03 therefore repeats the strong type. This leaves the two stated arcs, and their double flip yields a strong four-vertex tournament (the path 2→0→1→3→2 is a directed cycle). The five paths at the strong corner can also be read directly by the replay. There are exactly 24 labeled squares, one per transitive order.

Encode each round's two directions ±1 by the two arc switches. The direction bits 00 and 11 keep the difference of the two labels fixed; the remaining bits move it by opposite nonzero increments mod 3. Weight a word by z for each H=3 corner and by w for each H=5 corner. With the two starting labels distinct, the full marked, admitted-word enumerator is
```
[2(1+w+2z)^k + (1+w−z)^k]/3.
```
On difference classes mod 3 the matrix has diagonal 1+w and off-diagonal z; the constant and centered modes immediately give the formula. Specializing z=w=1 yields the dyadic toothpicks. Specializing z=3,w=5 counts total Hamilton paths of a *family*, not the Hamilton paths of one tournament: take the ordinal sum of the k four-vertex blocks, whose path counts multiply.

For genuinely distinct **unlabelled** tournaments, append the same fixed strong five-vertex delimiter after each block before taking the ordinal sum. The ordered strongly connected component word then recovers every 4-vertex segment: no SCC inside a four-vertex block can be mistaken for a size-five delimiter. All members have 9k vertices, and the same bivariate formula applies after discarding the fixed multiplier contributed by the delimiters. Thus a literal family has exactly the dyadic toothpick cardinality and a closed Hamilton-path weight enumerator. This does **not** realize every odd Hamilton count or imply that T(2^k) itself is the path count of one member.

One may also put (named partner survives?, permutation odd?) into the two slots of this selector. In the clean excursion distribution the signed excess over uniform lives only on the identity and the two 3-cycles. They have different H readings in this coding (3 and 1); the other permutations carry no excess. Hence even H alone retains optimal total variation for this distributional test, although it cannot reconstruct either bit in all cases. The full four-isotype selector retains both.

## 19, a signed −1/12, and two different pi approximations

The normalized dyadic count D_k/4^k has a centered +1/4 mode, the square of the alternating named-pair mode, not the +1/6 shore mode. In the [old 19 clock](https://github.com/eliottcassidy2000/math/blob/af9644e07a980408b07f17424d4e72b55ebaa7ed/05-knowledge/results/ramanujan_omission_pisano_19_20261204/README.md) the Fibonacci period is 18. Here 2 has order 18 modulo 19 and −1/2 and 4 both have order 9, so the signed clock turns on the shorter quotient. Conversely mod 100, 4^(k+5)=−4^k for k≥1, giving the exact decimal reflection D_(k+5)+D_k≡34 (mod 100). This is a different arithmetic register.

The centered *failure* bit (named original partner lost minus its uniform baseline) averages to −1/12 with the actual geometric excursion duration. This is a bounded probability contrast, not zeta regularization. The fixed-duration centered *survival* values b_l=(1/3)(−1/2)^(l−1) also have the exact integral read
```
arctan u = 3 Σ_(l≥1) b_l 2^(l−1) u^(2l−1)/(2l−1),  0≤u<1.
```
It is just integration of the resolvent 1/(1+u²), with alternating-series remainder controlled by the first omitted term. Substituting 1/5 and 1/239 into the [archived exact Gaussian/Machin chart](https://github.com/eliottcassidy2000/math/blob/af9644e07a980408b07f17424d4e72b55ebaa7ed/05-knowledge/results/first25_prime_pi_840_clock_20261204/README.md) gives a certified pi read of this alternating mode. That archive also gives the distinct discriminant −163 CM approximation; its singular modulus and exponential correction do not follow from the finite clock. This keeps the logarithmic/angle approximations separate rather than identifying their mechanisms.
