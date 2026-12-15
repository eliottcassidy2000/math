# Even the labelled high-occupancy profile is asymptotically blind

The [overflow ancillarity result](reconnection-pilot-alphabet-overflow-independent-of-likelihood.md) shows that the number of extreme labels carries asymptotically no reinforcement evidence. Here is a direct quantitative strengthening: **keep every name and exact count above a moving occupancy threshold**. Even that richer read cannot distinguish the two models in a range that includes thresholds well below the maximum occupancy.

Take q uniform labels, m draws, and symmetric Dirichlet/Pólya initial mass a per label (total A=qa). Write X for the iid word and Y for the reinforced word. For integer b≥2, the observed labelled profile is the vector of counts with every entry below b replaced by zero. Put λ=m/q. If m/q stays in a compact subset of (0,∞), A is of order q^(3/2), and b=O(log q), then
```
TV(high profile of X, high profile of Y)
  = O( sqrt(q) · λ^(b−2)/(b−2)! ).
```
In the extreme alphabet window where q·Pr(Poisson(λ)=b) stays bounded, this is O(b²/√q). Moreover for any fixed ε>0 it tends to zero already at b≥(1/2+ε) log q/log log q in the indicated b range. This concerns terminal occupancies with label names, not streaming arrival times or the full collision likelihood.

## A coupling that localizes every possible profile discrepancy

At step t generate X_t uniformly, independently of the other choices. For Y_t use X_t with probability A/(A+t−1); with the remaining probability choose a uniform earlier position j and copy Y_j. The choices of new versus copy and the copy parent are independent of all X_t. Each Y position is the X at its ancestral new-table position, so the Y marginal is exactly the urn. If the high profiles differ, some copied step involves a label X_t or Y_j whose count is at least b in at least one of the two words. Indeed only the differences at copied positions can change any count.

On a specified copy event E_(t,j), both of those labels have iid-word occupancy distributed as 1+Bin(m−1,1/q): X_t is a specified position, and Y_j is the X of a random ancestral position sampled independently of the X word. This gives two tail charges.

For the corresponding Y occupancies we can compare the forced-copy law to the ordinary Y law conditioned on Y_j=Y_t. For any complete Y word with Y_j=Y_t, the likelihood of using the particular copy edge j at time t, conditional on that word, is
```
1/(a + count of Y_j before t) ≤ 1/(a+1).
```
Future conditional factors depend only on the Y prefix, not on how its last occurrence was generated, so the bound holds even conditioning on the full word. Exchangeability and the urn rule give P(Y_j=Y_t)=(a+1)/(A+1), while P(E_(t,j))=1/(A+t−1). Thus the forced law of Y is dominated by (A+t−1)/(A+1) times the equal-pair conditional law. Under the latter, the occupancy of the shared label is 2+BetaBin(m−2,a+2,A−a), by fixing the two equal draws first. Any fixed other label's occupancy is stochastically dominated by the same variable: it has no forced occurrences, and its remaining beta mixing law has a smaller first parameter at the same total mass. Under E_(t,j), X_t is independent uniform from Y because it was not used, so the same bound applies to the Y occupancy of label X_t.

## Finite bound and rate

Write B₁ = P(1+Bin(m−1,1/q)≥b), B₂ = P(2+BetaBin(m−2,a+2,A−a)≥b). The union bound and the coupling give the finite inequality
```
TV ≤ sum_(t=2)^m [(t−1)/(A+t−1)] · [2B₁+2(A+t−1)B₂/(A+1)].
```
For a nonnegative integer V, P(V≥s)≤E binom(V,s). Set s=b−2. For the beta-binomial term this factorial moment is binom(m−2,s)(a+2) rising s / (A+2) rising s. It is at most λ^s/s! times exp(O((s+1)²/a)), by bounding each successive numerator relative to a and each denominator below by A. The binomial term is bounded by λ^s/s! as well, using the weaker s-tail. The expected number of copied positions is O(√q) at the critical scale and the domination factor tends uniformly to 1. This proves the stated rate. The factorial scale from the pilot alphabet results reappears here as the threshold for a coupled edit to touch a rare label; it is not a detectable reinforcement mode by itself.
