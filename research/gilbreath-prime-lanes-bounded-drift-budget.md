# Prime-wheel obstruction with resetting offsets and bounded drift

The [fixed-coordinate deletion sieve](https://github.com/eliottcassidy2000/math/blob/9b94f0d30407991e519891bbac66882ff21f90bd/research/gilbreath-prime-wheel-periodic-template-with-deletions.md) controls Hamming edits. Here an edit may rebase every later candidate. What matters is the set of distinct cumulative displacements it leaves in each lane, not the number of resets.

Take $r$ lanes of $B$ slots, with $p_{ij}=b_i+jD+e_{ij}$ for $0\le j<B$, integer pitch $D>0$, and arbitrary signed errors. Suppose at least $\delta rB$ slots are prime and the corresponding errors lie in sets $E_i$. Then
$$
\frac1r\sum_i|E_i|\ge \frac{\delta\varphi(D)}{2D}\log B.
$$

For each named error $e$, count primes in all $B$ slots of $b_i+e+jD$. The [short-interval Brun–Titchmarsh inequality of Montgomery and Vaughan](https://doi.org/10.1112/S0025579300004708) bounds this by $2BD/(\varphi(D)\log B)$; a nonprimitive lane contributes at most one, also covered. If a lane includes nonpositive values, discard those terms and cover the remaining interval by one of length $BD$. Sum over distinct offsets, not reset events. Errors may jump, recur, and cancel.

## Span feedback

Consider a list of $rB$ distinct increasing primes of span $W$, with lanes defined by index modulo $r$. Suppose a fraction $\delta$ of all slots fits drift intervals of width $H$, one interval per lane, about the same pitch $D$ but with arbitrary origins. Some lane then has at least $\lceil\delta B\rceil$ fitting slots. The first and last of those imply $D(\lceil\delta B\rceil-1)\le W+H$. On the other hand, each interval supplies at most $H+1$ offsets, where $H$ can be taken integral. Applying the preceding bound, for fixed $r,\delta>0$ and $W=O(rB\log B)$ we get
$$
H+1\gg_{r,\delta} \frac{\log B}{\log\log\log B},
$$
where the implied constant may also depend on the span constant. If $H\ge\log B$ this is immediate. Otherwise $D=O_{r,\delta}(\log B)$, and [Rosser–Schoenfeld's totient bound](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf) gives $D/\varphi(D)=O(\log\log\log B)$, using a constant bound for small $D$.

This complements the [telescoping pitch-error bound](https://github.com/eliottcassidy2000/math/blob/e22dd9257142fdfc87a49490383525c74bf0d970/research/gilbreath-prime-tail-telescoping-pitch-error-bound.md): one prices the count of broken joins, the other prices how many cumulative phases those joins visit. It rules out bounded-width tracking even with arbitrarily many rebases; it does not address the leading Gilbreath apex or unrestricted aperiodic tails.
