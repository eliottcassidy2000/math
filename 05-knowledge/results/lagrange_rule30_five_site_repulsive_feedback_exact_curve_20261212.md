# Exact five-site feedback threshold on the repulsive side

**Proved.** For the original marked five-site OR-mask gap in the memory-two isolated-zero gas, with fugacity λ>0 and repulsive distance-two factor 0<η<1, adaptive literal queries beat every fixed priority **if and only if**
$$
\lambda\eta^3 < 1-\eta.
$$
Above or at the curve there is a fixed priority that is exactly optimal. This is the same equation as the [three-site endpoint-first threshold](https://github.com/eliottcassidy2000/math/commit/d23354b4298e5c61d829b7b9a15b75cc205aff6b), despite being a different decision problem: a three-site interior first query can itself be a fixed priority. This extends [Kaczynski’s λ=1 no-feedback band](https://github.com/eliottcassidy2000/math/commit/60e8f6fcc0c9b2ec73876f7d677e3a84e7f427ac) across the whole repulsive half-plane. The attractive half-plane has the [separate exact gain](https://app.slack.com/archives/C0CR5PHT4LR/p1797050761986079).

## Finite decision census and compressed polynomials

The 13 possible zero sets are the independent sets of the five-site path. Include the exterior guard zeros at −1 and 7 for the interaction count. Group a tree’s total reads by (number of free zeros, number of distance-two pairs) in the order
```
(0,0), (1,0), (1,1), (2,1), (2,2), (3,4).
```
Each cost vector is evaluated against (1,λ,λη,λ²η,λ²η²,λ³η⁴). The Bellman recursion on the remaining candidate set gives 14 nondominated vectors; the 5! fixed priorities with forced-neighbor skipping give nine. For 0<η<1 discard the polynomials dominated for that entire range. Subtract 5+λ(11+10η)+λ²η(9+13η) and divide by λ. Put u=1−η, x=λη, y=λη². The surviving multisets can be represented by their minima as follows:
```
both:       P=2u*x+3y², Q=u+(1−2η)*x+3y², R=4y²
adaptive:   U=u−y+4y², V=−u*x+5y²
fixed:      W=(2η−1)*x+5y²
```
Thus the exact unnormalized feedback saving is λ[min(P,Q,R,W)−min(P,Q,R,U,V)]. Dividing by the partition function gives the conditional expected saving. The five-site decision is finite, but the sign test below is exact for all positive real parameters.

## Why a single cubic boundary suffices

Always W>V. Also U−Q=V−R=y²−u x. If y≥u/η this difference is nonnegative, so neither adaptive-only row can improve on the shared set, and neither can W. There is no gain. If y<u/η then U<Q and V<R. In the same range V−P=2y²−3u x<0. Hence every fixed candidate is beaten by at least one adaptive one, since W>V as well. The criterion y<u/η is exactly λη³<1−η.

## Reproducible finite census

For each candidate set and informative first query, add the two children's cost vectors and the vector of counts of current candidates by weight class; take the union over first queries and prune coordinatewise dominated entries. A one-element candidate set has zero cost. A fixed priority uses the same priority on every branch and skips only inferred bits. The following full lists (all first coordinates 5) allow a separate check of every compression; the five remaining coordinates retain their order above:
```
adaptive:
12 9 10 11 3; 13 8 10 11 3; 13 8 11 10 3; 12 9 11 10 3;
12 9 13 9 3; 13 8 12 9 3; 12 9 9 12 4; 13 8 9 12 4;
11 10 9 13 4; 11 10 10 12 4; 11 10 8 14 5; 12 9 8 14 5;
11 10 11 11 3; 11 10 12 10 3.
fixed:
12 9 10 11 3; 13 8 11 10 3; 12 9 9 13 4; 13 8 10 11 3;
12 9 12 10 3; 13 8 13 9 3; 11 10 9 13 4; 11 10 8 15 5;
11 10 11 11 3.
```
The recursion visited 57 nonsingleton candidate sets; the two minima were also replayed at 20,250 rational pairs (λ,η) by integer arithmetic. The rational grid is a check, not the proof of the continuous threshold.
