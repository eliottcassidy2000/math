# Exact prime density of marked and deck-invariant retractions

Combine [Gauss's squarefree transition](gauss_cubic_pants_squarefree_transition_norm_split_20261211.md)
with the [prime arrow law](kaczynski_prime_dependency_graph_exact_independent_arrow_law_20261211.md).
For a fixed odd squarefree clock \(N\) put \(L=\operatorname{ord}_N(-2)\),
\(H=|(-2)^L-1|\). For a new prime \(q\nmid N\) let \(A_q\) and \(B_q\)
be the least retraction scalars with a marked sheet and with full new
deck invariance, respectively.

For each \(p\mid H\), let \(e=v_p(H)\), \(h=v_p(L)\), and represent
the local pair by
\[
 (v_p(A_q),v_p(B_q))=(\min(e,(w-h)_+),\min(e,j)),
 \qquad j=v_p(q-1),\quad w=v_p(\operatorname{ord}_q(-2)).
\]
Then the pairs at distinct \(p\mid H\) are independent in natural
prime density. Their full local distribution is the displayed
pushforward of
\[
 \Pr(j=0,w=0)=\frac{p-2}{p-1},\qquad
 \Pr(j=J,w=k)=\frac{\varphi(p^k)}{p^{2J}}
 \quad(J\ge1,\ 0\le k\le J).
\]
In particular the respective **failure to split** densities are
\(p^{1-h}/(p^2-1)\) and \(1/(p-1)\). The density on which a mark
rescues a deck-invariant failure is their difference. Among failures
of deck invariance, the fraction not fixed by marking is
\(p^{1-h}/(p+1)\). These formulas also give products for prescribed
outcomes at any collection of old defect primes.

Indeed Gauss's retraction theorem gives the second exponent
\(\min(e,j)\), and the first as \(\min(e,v_p(k_q))\), where
\(k_q=\operatorname{ord}_q(-2)/\gcd(L,\operatorname{ord}_q(-2))\).
This is exactly the positive-part expression above. The joint
Kummer counting proof for the prime arrow law works before summing
over \(j\), and gives the asserted densities verbatim. Summing its
geometric weight tail for \(w>h\) proves the marked failure formula.
Thus even splitting **with** a marked sheet is itself a threshold
on an arrow, not merely presence or absence; automorphisms of the
new deck have an additional obstruction visible before that arrow
is read.
