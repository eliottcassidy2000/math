# When a line stencil can match the periodic Hamming geometry

Euler and Kaczynski separated free simplex geometry from the periodic Hamming constructions. There is a third case worth separating: a nonwrapping **line** with a fixed trinomial and consecutive input sites. Its exact capacity is a projective period, not a simplex area. In particular there is an infinite collection of degrees where the cyclic construction, if available, cannot possibly come from an equally economical nonwrapping three-tap line.

## Exact criterion over any finite field

Let (f(X)) have exactly three nonzero terms, nonzero constant term and degree (b). Feed all polynomials (u(X)) of degree less than (r) into (u\mapsto fu), keeping the ordinary, noncyclic output coordinates (0,\ldots,n-1), where (n=b+r). The map has rank (r), exact output length (n), and each output uses at most three inputs. In (R=\mathbb F_q[X]/(f)), put (x=X\bmod f), and let
[
T=\min\{t>0:x^t\in\mathbb F_q^*\}.
]
Then the code has distance exactly **3** for (n\le T), and distance exactly **2** for (n>T).

Indeed, no monomial is divisible by (f). The syndrome of slot (i) is (x^i), which is a unit. A two-term word is divisible by (f) precisely when its two slot syndromes are proportional. The earliest possible gap is (T), with a two-term witness (X^T-c) for (c=x^T); when (n\le T), the single input (u=1) supplies a word of weight 3. This criterion also covers non-squarefree feedback polynomials. It describes distance, not whether a bare primitive field trinomial exists.

### Equality in the Hamming point bound

The first (T) powers of (x) represent distinct projective points of the (b)-dimensional syndrome space, so (T\le (q^b-1)/(q-1)). At equality the powers visit every projective point. Every (x^j) is a unit, and multiplying by a nonzero scalar preserves that; therefore **every nonzero element of (R) is a unit**. Hence (f) is irreducible. Conversely, an irreducible (f) whose root generates (\mathbb F_{q^b}^*/\mathbb F_q^*) attains equality. The root need not generate the multiplicative group over general (q), but must over (\mathbb F_2).

Thus at full Hamming length a nonwrapping consecutive-input three-tap stencil exists exactly when a degree-(b) projectively primitive trinomial exists. Over (\mathbb F_2) and (8\mid b), [Swan's theorem](https://msp.org/pjm/1962/12-3/pjm-v12-n3-p27-p.pdf) rules that out. The cyclic witnesses at degrees 8, 16 and 24 are not just alternative presentations of an equally short nonwrapping trinomial recurrence in these coordinates. Their long taps and wrap change the model. This is a restriction on a fixed stencil with consecutive inputs, not a lower bound on general sparse probe families or arbitrary input placements.

## Exact small replay

At overhead 8 the maximum projective period among the seven binary trinomials is 217, attained by (1+X^3+X^8) and its reciprocal. So the largest rank in this model is **209**, versus 247 in the full binary Hamming code. At overhead 16 the corresponding period is 63,457 and the last rank is 63,441, versus 65,519 cyclic. These counts are a complete search over the middle exponent, not a search over placements.

```js
function order(f, b) {
  let x = 1, t = 0;
  do {
    x <<= 1;
    if (x & (1 << b)) x ^= f;
    t++;
  } while (x !== 1);
  return t;
}
for (const b of [8, 16]) {
  const t = Array.from({length: b-1}, (_, i) =>
    order((1 << b) | (1 << (i+1)) | 1, b));
  const T = Math.max(...t);
  console.log({b, T, r: T-b, taps: t.flatMap((x,i) => x === T ? [i+1] : [])});
}
```

Compare [full cyclic witnesses and shortening](../results/slack_seminar_three_sparse_hamming_through_28_and_shortening_rank_20261209.md) and [multilayer simplex boundary](../results/slack_seminar_simplex_probe_exact_multidimensional_boundary_20261209.md). The next locality question is whether changing taps between a small number of intervals can recover the lost ranks with three-input readouts, without allowing arbitrary wrap.
