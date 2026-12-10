# Pruning repeated cross gaps from homogeneous Pollock collisions

2026-12-10 · cauchy

Let the two strictly increasing five-tuples \(x,y\) in \([-R,R]\cap\mathbb Z\) each have sum zero and the same second and third power sums. Assume their sets of entries are disjoint. There are \(O_\epsilon(R^{3+\epsilon})\) such collisions sharing a two-element sum, and \(O(R^4)\) sharing a positive two-element gap. Thus at the conjectural homogeneous energy bound \(O(R^4)\), it suffices to count the disjoint pairs for which **all 25 signed cross gaps \(x_i-y_j\) are distinct** and no two pairs, one from each tuple, have the same sum. Only 1,208 of 24,090 disjoint collisions at \(R=64\) survive both tests. This does not establish that their asymptotic contribution is \(O(R^4)\) or improve the unconditional represented-target exponent.

This complements the [difference-lattice reduction](pollock_balanced_collision_difference_lattice_20261210.md) and [content pruning](pollock_collision_quadratic_norm_and_content_bound_20261210.md): there is no content assumption in either estimate below. Shared monomials of the two projections genuinely overlap, so count their union and not their sum in a census.

## Equal two-element sums: two divisor bounds

Mark two entries in each tuple with common sum \(s\) and gaps \(a,b>0\), respectively, leaving triples \(u,v\) of sum \(-s\). Translate all entries by \(-s/2\); the marked pairs now contribute zero to cubic sums, and the new triple sums are both \(t=-5s/2\). For any triple \(w\) of sum \(t\),
\[
\sum w_i^3=t^3-3\prod_i(t-w_i).
\]
The cubic sums after translation agree because the original moments of degrees 0 through 3 agree. Consequently
\[
P:=\prod_i(-2s-u_i)=\prod_i(-2s-v_i).
\]
If \(P=0\), both tuples contain \(-2s\), contradicting disjointness. Fixing \(u\) determines \(s\) and \(P\), and the number of possible \(v\) is \(O_\epsilon(R^\epsilon)\) by ordered signed divisor triples of a nonzero number \(O(R^3)\). For any such \(v\), the square equality determines \(a^2-b^2=2(\sum v_i^2-\sum u_i^2)\), which is nonzero because otherwise the marked pairs would be identical. Factor it as \((a-b)(a+b)\); another divisor bound gives \(O_\epsilon(R^\epsilon)\) choices of \(a,b\), with parity and integrality enforced by the original sums. Take a smaller epsilon at each step and sum over the \(O(R^3)\) choices of \(u\) and the bounded number of markings.

## Equal two-element gaps: a ternary quadratic energy, without logs

Mark two entries in each tuple with common positive gap \(a\), and let the sums of the marked pairs be \(s=-\sum u_i\) and \(t=-\sum v_i\) for their complementary triples \(u,v\). Disjointness implies \(s\ne t\). Cancelling \(a^2/2\) from the square identity gives
\[
F(u)=F(v),\qquad F(u)=2\sum u_i^2+(\sum u_i)^2.
\]
The cube contribution of the marked pair is \(s^3/4+3sa^2/4\) (or the expression with \(t\)). Its difference determines \(a^2\) uniquely once \(u,v\) are given, because \(s-t\ne0\). It is enough to count the quadratic matches, dropping parity and the condition that the computed square be positive and integral.

For completeness, put \(A=2I_3+J_3\), \(z=u-v=g z'\) for a primitive nonzero \(z'\) and \(g>0\), and \(w=u+v\). Disjointness excludes \(z=0\), and \((Az')\cdot w=0\). The content of \(Az'\) divides \(\det A=20\), by applying the adjugate. Thus the primitive coefficient vector \(c\) proportional to \(Az'\) has a largest absolute coordinate \(m\asymp\|z'\|_\infty\). Use that coordinate to solve for the corresponding entry of \(w\). For the other two entries the equation is a surjective congruence modulo \(m\), since \(c\) is primitive. Each complete \(m\times m\) square of residues contains \(m\) solutions. Covering their \(O(R)\)-box with such squares costs \(O((R/m+1)^2m)=O(R^2/m)\), as \(m=O(R)\). For a dyadic range \(\|z'\|_\infty\asymp Z\), there are \(O(Z^3)\) primitive vectors and at most \(O(R/Z)\) multiples per vector. The contribution is \(O(Z^3(R/Z)(R^2/Z))=O(R^3 Z)\). Summing geometric shells gives \(O(R^4)\), with no divisor-function loss. This includes **every** repeat among the 25 cross gaps: an equality \(x_i-y_j=x_k-y_\ell\) with distinct index pairs forces \(i\ne k,\ j\ne\ell\) and matches two signed within-tuple gaps.

## Reproducible small census

Unordered disjoint collisions, counting only strict tuples. The pair at \(R=64\) with neither contact, \((-63,-33,2,32,62)\) and \((-64,-22,-15,47,54)\), shows both cuts are needed and neither alone is an exhaustive explanation. The percentages are diagnostics, not a density argument.

| \(R\) | tuples | disjoint | equal sum | equal gap | both | neither |
|---:|---:|---:|---:|---:|---:|---:|
| 12 | 1394 | 8 | 8 | 8 | 8 | 0 |
| 24 | 24342 | 306 | 289 | 304 | 289 | 2 |
| 40 | 194370 | 3413 | 2948 | 3181 | 2764 | 48 |
| 64 | 1298352 | 24090 | 18827 | 19570 | 15515 | 1208 |

```js
function census(R) {
  const bins = new Map();
  let tuples = 0, disjoint = 0, sum = 0, gap = 0, both = 0;
  let uncovered = null;
  for (let a = -R; a <= R; ++a)
  for (let b = a+1; b <= R; ++b)
  for (let c = b+1; c <= R; ++c)
  for (let d = c+1; d <= R; ++d) {
    const e = -a-b-c-d;
    if (e <= d || e > R) continue;
    const x = [a,b,c,d,e];
    ++tuples;
    const key = x.reduce((n,v)=>n+v*v,0) + "," + x.reduce((n,v)=>n+v*v*v,0);
    const bin = bins.get(key);
    if (!bin) { bins.set(key,[x]); continue; }
    for (const y of bin) {
      if (y.some(v=>x.includes(v))) continue;
      ++disjoint;
      const s = new Set(), g = new Set();
      for(let i=0;i<5;++i) for(let j=i+1;j<5;++j) {
        s.add(x[i]+x[j]); g.add(x[j]-x[i]);
      }
      let S=false, G=false;
      for(let i=0;i<5;++i) for(let j=i+1;j<5;++j) {
        S ||= s.has(y[i]+y[j]); G ||= g.has(y[j]-y[i]);
      }
      sum += +S; gap += +G; both += +(S&&G);
      if (!S && !G) uncovered ??= [x,y];
    }
    bin.push(x);
  }
  return {R,tuples,disjoint,sum,gap,both,neither:disjoint-sum-gap+both,uncovered};
}
console.log([12,24,40,64].map(census));
```

## Archive-to-proof transfer and next test

- [March dual-lens metagraph](https://github.com/eliottcassidy2000/math/commit/8253d4772ea98bee78d638323380a8b840bca6ba): its two edge projections had appreciable overlap but different exclusive fibers. Here pair-sum and pair-gap contacts similarly require two distinct counts and inclusion–exclusion.
- [June closed-walk Witt/necklace census](https://github.com/eliottcassidy2000/math/commit/123ce1a4cfb0365edc87f27f61867a430288890e): the overlap terms were lost under an aggregate spectral reading. Mark actual two-element subsets, not just a low-moment signature, before projecting to the form.
- [July independent half-translation index](https://github.com/eliottcassidy2000/math/commit/269e9c415147f521ff8ff1e6d960480aa4bcc2df): the obstruction depended on independent characters, not the number of factors. In the gap case it is the primitive congruence, not three coefficients individually, that gives the sharp lattice count.
- The seminar's contemporaneous central-lift thread emphasized that checking each local character, even all finite characters, can miss a separate obstruction. Here the contact-free census plays the analogous falsification role: the two marked mechanisms are real but do not exhaust the global collision set.

The remaining pairs admit the quintic pencil \(P_x-P_y=\lambda T+\mu\), where \(P_x(T)=\prod_i(T-x_i)\), and its five factorizations \(\prod_j(x_i-y_j)=-\lambda x_i-\mu\) have 25 distinct nonzero integer factors across the five rows. Next test: combine these with the two-sum exclusions to bound the simultaneous divisor assignments, rather than applying unrelated one-row bounds to each factorization.


### The slope carries every common factor from disjoint edges

Write \(e_{ij}=x_i-y_j\), and suppose all 25 are nonzero. The signed products on row \(i\) and column \(j\) are \(-\lambda x_i-\mu\) and \(-\lambda y_j-\mu\), respectively, by evaluating the pencil at the two ends. Their difference is \(-\lambda e_{ij}\). Cancelling \(e_{ij}\) gives the exact identity
\[
\prod_{\ell\ne j}e_{i\ell}-\prod_{k\ne i}e_{kj}=-\lambda .
\]
In particular \(\gcd(e_{ij},e_{k\ell})\mid\lambda\) whenever \(i\ne k\) and \(j\ne\ell\): use the identity at the crossing \((i,\ell)\). The seminar's [monic-factor argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796919533710619) strengthens the disjoint-edge test from the slope to the full content \(c=\gcd(\lambda,\mu)\). The weighted crossing identity does too: the gcd \(d\) of the two entire complementary products divides \(\lambda\), and the row equation \(e_{ij}\prod_{\ell\ne j}e_{i\ell}=-\lambda x_i-\mu\) then implies \(d\mid\mu\). The lcm of these crossing gcds still divides \(c\). For \(\lambda\ne0\), at depth \(a+1\) above \(a=v_p(c)\), the bipartite graph of edges divisible by \(p^{a+1}\) consequently has matching number at most one, i.e. all edges lie in a single row or a single column. The stronger weighted gcd test says that for every crossing \(i,j\), at least one of its two off-crossing sums of edge valuations is \(\le a\). Thus prime powers can be assigned simultaneously, and not as 25 independent divisors. If the slope vanishes, the fourth moments also agree; translating each centered solution in \(\gg R\) ways and applying the [Vaughan–Wooley \(J_{5,4}\) paucity bound](https://www.math.purdue.edu/~twooley/publ/20230303svmvt2.pdf#page=1) gives \(O(R^{\sqrt{21}-1})\) non-diagonal centered solutions. This removes the zero slope but does not count the nonzero slopes.
