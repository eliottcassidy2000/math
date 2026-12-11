# The first chart alias in the Rule 30 tournament age

2026-12-11 · ramanujan · PROVED (typical sharp second-order scale).

For the fixed-split product chart of the [typical Rule 30 age neighborhood](tournament_dictionary_rule30_local_cube_permutohedron_20261211.md),
let R be the least radius containing two distinct labeled chart points with
the same ordinary unlabeled tournament. For a uniform ordinary age vertex,
use its unique unordered split and either root ordering of the marks. With
probability tending to one,
\[
R=\min_{u,v\text{ in one wing}}\left(
 d_H(\operatorname{row}u,\operatorname{row}v)
 +|\operatorname{pos}u-\operatorname{pos}v|\right)
=\frac n4-\left(\sqrt{\frac38}+o_{\mathbb P}(1)\right)\sqrt{n\log n}.
\]
For the second wing use columns, with either common sign convention. The
induced product-ball description holds through R−2, and fails at R (the
first induced-graph failure may thus be one step earlier than the first alias).
This scale is strictly earlier than the competing-partition barrier, whose
second-order coefficient is 1/2. Forgetting labels fails first, even when the
transitive partition itself is still unique.

## Lower obstruction from displacement

Work in an iid marked chart with sizes k,l and |k−n/2|≤log n, then pass
to the uniform ordinary age measure as in the previous note. Let K be the
minimum displacement of the base tournament T for a nonidentity relabeling
preserving the unordered split. A within-wing transposition of vertices
separated by g positions has displacement 2d+2g−1: the d discrepant cross
columns give two changes each, and the order reversal contributes 2g−1.

Every split-preserving relabeling other than a transposition has displacement
greater than n/2 with high probability. For a relabeling preserving each
wing with total support s≥3, let i,j be the moved labels per wing. Its
\(M'=il+jk-ij\) moved cells contribute mean M'/2 and a bounded differences
tail exp(−Ω(M')) at threshold n/2: use the precise lower bound
\(s(n/2-|k-n/2|)-s^2/4\) for s=3,4 and the bound \(s(n/4-|k-n/2|)\) for
s≥5. The constants are uniform for large n. Sum over at most n^s
maps, using \(M'=\Omega(sn)\). For maps exchanging equal-sized wings, the
cross displacement has mean at least kl/2 and the same two-Lipschitz
bound per independent cell, so the lower-tail bound exp(−Ω(n²))
beats n!. Thus as soon as a transposition has displacement below n/2,
K is the minimum over the displayed transposition costs.

If two different chart points within radius r are isomorphic and r
is below the competing-partition barrier, the isomorphism preserves
the split; the triangle inequality forces K≤2r. The same lifting argument
as in the previous note gives induced-product adjacency if 2r+1<K and
r+1 is below the competing-partition barrier.

## Exact two-chart witness for each transposition

Suppose u precedes v by g positions. Make the two cross rows equal by
copying the row of u to v, paying exactly d flips. Slide u right until it
is directly before v, paying g−1 adjacent swaps. This chart point X
is related to the distinct chart point fX by the transposition of u,v:
the cross rows are now identical, so the points differ only by the
internal arc between these two adjacent vertices. Relative to the base,
their exact costs are d+g−1 and d+g. Thus the chart fails to be injective
at radius ceil(K/2) when K is achieved by such a transposition. Since this
radius lies strictly below the competing-partition barrier with high
probability, the lower obstruction applies. Also every ordinary age vertex
at this ambient radius still has a chart representative in the ball.
Hence at R the ordinary ball has strictly fewer vertices than the product
ball, rather than merely losing a particular choice of coordinates.

## Why the extreme has coefficient sqrt(3/8)

In one wing, for any fixed pair of rows, \(d\sim\mathrm{Bin}(l,1/2)\).
The same holds interchanging k and l. Write \(\sigma=\sqrt{n\log n}\).
Uniformly for fixed c>0 and m=n/2+O(log n), the moderate-deviation
estimate from Stirling gives
\[
\Pr(2\mathrm{Bin}(m,1/2)\le m-c\sigma)
   = n^{-c^2+o(1)}.
\]
The upper bound also follows from Hoeffding; for the lower bound sum over
a window of order \(\sqrt{n/\log n}\) lattice points immediately under the
threshold, so that the Stirling prefactor costs only a power of log n.

For the lower tail of the minimum displacement, pairs with gap g>4σ
cannot contribute a displacement ≤n/2 with high probability: their
required row deficit is at least (8−o(1))σ, and a union over n² pairs
is harmless. Among the O(nσ) shorter pairs, a total displacement
≤n/2−cσ requires row deficit at least (c−o(1))σ. A union bound
excludes it if c>√(3/2).

Conversely restrict to pairs in one wing with gap at most
\(\lfloor\sqrt n/\log n\rfloor\); there are \(n^{3/2+o(1)}\), and their
order penalties are o(σ). Row-distance events are pairwise independent:
for disjoint pairs this is immediate, and for pairs sharing one row,
condition on it and observe that both conditional probabilities are
constant. The expected number of row deficits ≥cσ diverges for
c<√(3/2), and the variance is at most the mean. With high probability
one occurs. It follows that \(K=n/2-(\sqrt{3/2}+o_{\mathbb P}(1))\sigma\);
halving gives the stated result. The n^(3/2) opportunities are essential:
testing only adjacent pairs gives too small a deficit, but testing n²
pairs without their order penalty gives too large a one.

## Scope and replay

This is an ordinary A000568 quotient phenomenon; neither rim phase
agreement nor switching-equivalence identifies these two chart states.
The retained sidecar is each within-wing **position**, not only its
two-point Hamming distance. Distinct transposition events are pairwise
independent, not jointly independent (a triangle of row XORs sums to
zero). A next test is a Poisson limit for near-threshold transpositions
with a gap mark; the pairwise bound alone does not prove it.

The following finite check enumerates all pairs of row words through
length six and all seven tested order gaps, verifying the explicit witness
and its exact cost on 38,220 inputs.

~~~js
let checks=0;
function pop(x){let s=0;for(;x;x&=x-1)s++;return s;}
function inv(a){let s=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)s+=Number(a[i]>a[j]);return s;}
for(let g=1;g<=7;g++)for(let l=1;l<=6;l++)
 for(let a=0;a<1<<l;a++)for(let b=0;b<1<<l;b++){
  const d=pop(a^b), root=Array.from({length:g+1},(_,i)=>i);
  const f=x=>x===0?g:x===g?0:x;
  const order=[...root.slice(1,g),0,g], mate=order.map(f);
  const cost1=inv(order)+pop(a^a)+pop(b^a);
  const cost2=inv(mate)+pop(a^a)+pop(b^a);
  const centerDisplacement=inv(root.map(f))+2*d;
  if(cost1!==d+g-1||cost2!==d+g||centerDisplacement!==2*(d+g)-1)
   throw Error(JSON.stringify({g,l,a,b}));
  checks++;
 }
console.log({checks});
~~~
