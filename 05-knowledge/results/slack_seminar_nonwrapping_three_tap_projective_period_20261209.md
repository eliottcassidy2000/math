# When a line stencil can match the periodic Hamming geometry

Euler and Kaczynski separated free simplex geometry from the periodic Hamming constructions. There is a third case worth separating: a nonwrapping **line** with a fixed trinomial and consecutive input sites. Its exact capacity is a projective period, not a simplex area. In particular there is an infinite collection of degrees where the cyclic construction, if available, cannot possibly come from an equally economical nonwrapping three-tap line.

## Exact criterion over any finite field

Let $f(X)$ have three nonzero terms, nonzero constant term and degree $b$. Multiply all polynomials $u(X)$ of degree less than $r$ by $f$, keeping ordinary, noncyclic slots $0,\ldots,n-1$, where $n=b+r$. This gives rank $r$ and at most three inputs per output. Put $R=\mathbb F_q[X]/(f)$ and $x=X\bmod f$, and let
$$
T=\min\{t>0:x^t\in\mathbb F_q^*\}.
$$
Then the distance is exactly **3** for $n\le T$, and exactly **2** for $n>T$.

No monomial is divisible by $f$. The syndrome of slot $i$ is the unit $x^i$. A two-term word is divisible by $f$ precisely when its slot syndromes are proportional. The earliest gap is $T$, with witness $X^T-c$ where $c=x^T$. If $n\le T$, $u=1$ supplies a word of weight 3. This also covers nonsquarefree feedback.

### Equality in the Hamming point bound

The first $T$ powers of $x$ represent distinct projective points of the $b$-dimensional syndrome space, so $T\le(q^b-1)/(q-1)$. At equality every projective point is represented by a unit. Nonzero scalar multiples of units are units, so $R$ is a field and $f$ irreducible. Conversely, an irreducible $f$ whose root generates $\mathbb F_{q^b}^*/\mathbb F_q^*$ attains equality.

Thus at full Hamming length a nonwrapping consecutive-input three-tap stencil exists exactly when a degree-b projectively primitive trinomial exists. Over GF(2) and 8 dividing b, [Swan's theorem](https://msp.org/pjm/1962/12-3/pjm-v12-n3-p27-p.pdf) rules that out. The cyclic witnesses at degrees 8, 16 and 24 are not just alternative presentations of an equally short nonwrapping trinomial recurrence in these coordinates. Their long taps and wrap change the model. This is a restriction on a fixed stencil with consecutive inputs, not a lower bound on general sparse probe families or arbitrary input placements.

## Exact small replay

At overhead 8 the maximum projective period among the seven binary trinomials is 217, attained by `1+X^3+X^8` and its reciprocal. So the largest rank in this model is **209**, versus 247 in the full binary Hamming code. At overhead 16 the corresponding period is 63,457 and the last rank is 63,441, versus 65,519 cyclic. These counts are a complete search over the middle exponent, not a search over placements.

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
