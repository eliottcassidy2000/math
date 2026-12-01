# Ten odd sporadic isogeny levels: keep the point, the dual, and the twist apart

## 1. Where the ten come from

These are exactly the **odd positive-genus** levels \(N\) for which
\(X_0(N)(\mathbb Q)\) contains a noncuspidal point. Such a point
records a rational cyclic isogeny, up to geometric isomorphism of
the presentation, not a rational point of order \(N\) on the
elliptic curve. The [Mazur–Kenku list](https://arxiv.org/pdf/1509.00528#page=8)
of rational cyclic degrees is \(1,\dots,19,21,25,27,37,43,67,163\).
Removing even and genus-zero levels gives the ten. The only even
sporadic level is 14. The positive genus does not by itself imply
finiteness of rational points; here the cardinalities are established
and summarized in [Jeon–Kwon, Table 2](https://arxiv.org/html/2512.21088v1#S4).

| Level | Genus of \(X_0(N)\) | Rational noncusps | Fixed by Fricke | Earlier repo connection |
|---:|---:|---:|---:|---|
| 11 | 1 | 3 | 1 | First shared entry of the Euler-prime and Heegner lists; [Kronecker ranking excess](https://github.com/eliottcassidy2000/math/commit/309af1b454e9cb2814a33fdecd14cace29f54901). |
| 15 | 1 | 4 | 0 | Largest path count at size five in the [small straddle census](../bridge_19_20_21_20261201/README.md); here the four objects are the directions of the \(3\)-by-\(5\) isogeny square. |
| 17 | 1 | 2 | 0 | [Fermat path count and prime square-sum isolate](https://github.com/eliottcassidy2000/math/commit/9269d70b5a40fec1ae7b4b6fc66ef5881e235fcb). |
| 19 | 1 | 1 | 1 | [Paley core whose projective border has order 20](../bridge_19_20_21_20261201/README.md); here the unique point has CM discriminant \(-19\). |
| 21 | 1 | 4 | 0 | [The path-count gap, Fano flag count and second straddle mechanism](../deficit_fixedpoint_fano_20261201/README.md); here the four objects are from \(3\) and \(7\). |
| 27 | 1 | 1 | 1 | [Order-27 Paley and doubly regular tournaments](https://github.com/eliottcassidy2000/math/commit/c98a09856ad38a6940b364c0668f0d8d05b3086b); the discriminant \(-27\) is **nonfundamental**. |
| 37 | 2 | 2 | 0 | An [isolated prime below 100](../bridge_19_20_21_20261201/README.md); the only higher-genus member here with non-CM points. |
| 43 | 3 | 1 | 1 | [Paley 43](https://github.com/eliottcassidy2000/math/commit/c98a09856ad38a6940b364c0668f0d8d05b3086b) and [the failed order-6 projective-plane closure](../bridge_19_20_21_20261201/README.md), two different uses of the same label. |
| 67 | 5 | 1 | 1 | [The 67-gon and its doubling parity](https://github.com/eliottcassidy2000/math/commit/f04aade881e17f46204ff07b754ff5ac4a1e6bed) and [the prime contact recovered at 257](../bridge_19_20_21_20261201/README.md). |
| 163 | 13 | 1 | 1 | Last [Heegner field in the unit-distance rotation comparison](https://github.com/eliottcassidy2000/math/commit/0d4702c46b6f80cdf30f4360305d99b078a0c566). |

The ten form a divisibility antichain. More exactly, they are the
positive-genus part of the maximal elements of the **odd** cyclic-degree
poset; the two additional maxima are 13 and 25. Along a rational cyclic
isogeny the unique subgroup of each divisor order is rational, which
is why divisibility is the natural order here. This distinguishes
the two types of maximality: a larger degree can be excluded while
the maximal degree itself still permits an infinite family.

## 2. The natural fixed/moved counts and where the extra bits live

The Fricke involution \(w_N\) sends the isogeny to its dual. Its fixed
points on the ten fibers are exactly the six CM points with
discriminants \(-11,-19,-27,-43,-67,-163\). The known classification
of the points and their CM status is used here; see
[Mazur](https://www.math.columbia.edu/~goldfeld/Mazur-Goldfeld1978.pdf),
[Lozano-Robledo, Table 1](https://alozano.clas.media.uconn.edu/wp-content/uploads/sites/490/2014/01/lozano-robledo_ramification_bounds_v36.pdf#page=8)
and [Jeon–Kwon, Table 3](https://arxiv.org/html/2512.21088v1#S4).
At 11, there is also a non-CM pair. At 15 and 21 all four source
\(j\)-invariants in each fiber are nonintegral: reducing the \(j\)'s
from the explicit models gives denominators \(32768,8,2,32\) and
\(128,2097152,2,8\), respectively. Hence none is CM. A fixed point
for the exact-divisor involution \(w_d\) would identify its source
with the degree-\(d\) quotient, giving a nonscalar geometric
endomorphism when \(d\) is not a square. Therefore the groups
\(\langle w_3,w_5\rangle\) at 15 and \(\langle w_3,w_7\rangle\)
at 21 act freely on their four-point fibers. Each fiber is one
Klein-four orbit, on which simultaneous toggling is ordinary duality.

This yields an exact ledger:

| Which object is counted? | Count |
|---|---:|
| Odd sporadic levels | 10 |
| Noncuspidal rational points above them | 20 |
| Fricke orbits | 13 (six fixed, seven pairs) |
| Orbits under all exact-divisor Atkin–Lehner involutions | 11 (six fixed, three pairs, two four-point orbits) |

Thus the 20→10 antipodal quotient from the dodecahedron to Petersen
in [the 19–20–21 bridge](../bridge_19_20_21_20261201/README.md)
cannot model Fricke at the object level: that quotient is free,
whereas Fricke has six fixed points. The 12 presentations, eight fixed points, and two paired orbits
from the [ten small tournament flags](../torsion_thresholds_square_sum_20261129/README.md)
also differ. A coincidence of support sizes is not an equivariant
identification.

**A twist bit under every coarse CM fixed point.** For these six
discriminants take \(D=-N\), \(K=\mathbb Q(\sqrt D)\) and
\(\alpha=\sqrt D\in\mathcal O_D\). Its multiplication matrix in the
basis \(1,\omega=(1+\sqrt D)/2\) has columns
\((-1,2)^{\mathsf T}\), \(((D-1)/2,1)^{\mathsf T}\).
It has determinant \(N\) and an entry 1, so its Smith entries are
\(1,N\) and its geometric kernel is cyclic. This also works at
27: \(\sqrt{-27}=3\sqrt{-3}\), but \(\sqrt{-3}\) is not an element
of \(\mathcal O_{-27}\), so an argument factoring through \([3]\)
in that endomorphism ring would be wrong.

For any model \(E/\mathbb Q\) at this CM point, Galois acts on
\(\alpha\) by the quadratic sign \(\chi_K\); one sees the sign
also from its eigenvalue on an invariant differential. Hence the
kernel is rational. On the coarse modular curve the point is
Fricke-fixed, since the geometric dual of \(\alpha\) is \(-\alpha\).
 Let \(\phi:E\to E/\ker\alpha\) be the rational
quotient and \(i:E/\ker\alpha\to E\) the geometric isomorphism with
\(i\phi=\alpha\). Applying Galois gives
\({}^{\sigma}i=\chi_K(\sigma)i\). Consequently the quotient is
**the \(K\)-quadratic twist of the source over \(\mathbb Q\)**.
Here the \(j\)-invariants are not \(0\) or 1728, and the nontrivial
quadratic twist is not isomorphic over \(\mathbb Q\). The dual
exchanges the two twist classes, although the point stays fixed
in the coarse modular description. There is no claim of a
nonsquare-degree endomorphism defined over \(\mathbb Q\) on the
original model. This is a precise comparison with a metagraph
that looks fixed after forgetting a presentation bit.

## 3. Three triples and a distinguished level

Splitting by genus one versus higher genus, and by presence of a
Fricke-fixed point, gives
\[
\begin{array}{c|cc}
 &\text{fixed point}&\text{no fixed point}\\\hline
g=1 &11,19,27&15,17,21\\
g>1 &43,67,163&37 .
\end{array}
\]
The resulting \(3+3+3+1\) is exactly the orbit-size pattern of an
order-three permutation on the ten two-subsets of five labels,
the Petersen address model. Rotate three labels and fix two. The
pairs inside the rotating triple, the mixed pairs to each fixed
label, and the pair of fixed labels give the four blocks. This
only compares orbit **shapes**. No arithmetic rotation with these
orbits preserves the displayed genera and fiber cardinalities:
the higher CM triple already has genera \(3,5,13\), and the genus-one
fibers in a triple do not all have the same cardinality. Likewise
the [\(p^2qr\) ten-divisor chart](https://github.com/eliottcassidy2000/math/commit/ea44263007b02dc5052521b4346844794bf6e033)
splits into \(3+4+3\) by \(p\)-exponent after deleting the two ends;
this does not give a map on isogenies.

The five fundamental CM levels are \(11,19,43,67,163\). Their
\((N+1)/4\) values are exactly \(3,5,11,17,41\), giving the
[repo's Euler-prime/Heegner map](https://github.com/eliottcassidy2000/math/commit/309af1b454e9cb2814a33fdecd14cace29f54901)
on this subfamily. All five have natural quadratic-residue
tournament ordering excess \(N\), by the class-number identity
(and the replay directly sums the signs). In contrast the
imprimitive character at 27 repeats the modulo-3 word
\((0,+1,-1)\). Its Kronecker oriented graph has three independent
groups of nine, with cyclic intergroup directions, and in the
natural integer order its signed excess is only **9**. Indeed
for \(n=3m\) the excess is the sum of \(m\) differences
\((n-3j-1)-(n-3j-2)=1\). This is not the Paley tournament over
\(\mathbb F_{27}\). Thus even the CM-fixed property does not
transport structural equality between the two 27 contact boards.

## 4. Compare with actual tournament path counts

The replay supplies explicit witnesses for all nine labels other
than 21. The least tournament orders, found by fixing one Hamilton
spine and exhausting its free orientations through order seven
(with one eight-vertex witness), are
\[
(5,5,6,6,\ \text{absent},\ 6,6,6,7,8)
\]
in the displayed level order. Fixing a spine loses no tournaments
up to relabeling, by Rédei's theorem. The forbidden status of 21
uses [the known exclusion](../../../06-writeups/research-document-for-mathematicians.md)
rather than this finite scan. In particular 21 supports a full
two-bit isogeny square on the arithmetic side, while the tournament
side has a hole flanked by the
[same-arc \(19\to23\) jump](../bridge_19_20_21_20261201/README.md).
The other Chan–Pak hole, 7, is a rational cyclic degree too, but
belongs to the genus-zero family instead. Any proposed structural
transport of holes would therefore need to survive the genus-zero
filter and the distinction between support and duality orbits.

Run [replay.js](replay.js) with Node for the exact genus/class
number computations, point-count bookkeeping (with the published
point counts as inputs), and tournament census.
