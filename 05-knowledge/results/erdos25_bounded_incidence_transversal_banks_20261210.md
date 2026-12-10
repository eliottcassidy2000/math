# Bounded-incidence prime banks still have exponentially small activated tails

**PROVED.** The [activated transversal bound](erdos25_transversal_banks_uniform_activated_tail_20261210.md)
does not actually require disjoint banks. Suppose there are n
finite banks of prime/residue tags, each using at most one tag per
prime, with reciprocal mass at most B. Each prime appears in at
most D banks, where B and D are fixed. A rule chooses one tag from
each bank; discard incompatible choices and activate a compatible
rule at the product of its **distinct** primes, so a prime chosen
in more than one bank is counted just once. Any subfamily of
these rules is allowed. Uniformly in X>=1, its activated density
up to X is O_(B,D)(exp(−c_(B,D)n)) for some c_(B,D)>0.
In particular summable block bounds give natural density
equal to Haar, even if distinct blocks use the same primes.

There need not be a large set of completely disjoint banks:
pairwise intersections could all be nonempty while each coordinate
belongs to only two banks. The replacement for independence is an
integrated bound on the polynomial approximation, not a coloring
of the bank-intersection graph.

## 1. A nonnegative majorant with uniformly bounded L^D norm below one

At a cutoff Y let R_i be the number of matched prime tags <=Y
in bank i. For odd d put
```text
U_i = sum_(h=1)^d (−1)^(h+1) C(R_i,h).
```
It is nonnegative and exceeds the bank-hit indicator by at most
C(R_i,d+1). On Haar space R_i is a sum of independent Bernoulli
variables within one bank. Its probability of vanishing is at
least exp(−2B), since all probabilities are at most 1/2. Also
E[t^R_i]≤exp(B(t−1)) for t>=1. Using
C(R_i,d+1)^D ≤ 2^(D R_i) 1_(R_i≥d+1), we get
```text
E[C(R_i,d+1)^D] ≤ 2^(−d−1) exp(B(2^(D+1)−1)).
```
By the triangle inequality in L^D, a sufficiently large **fixed**
odd d=d(B,D) gives uniformly ||U_i||_D≤ρ<1. This works even
when the cutoff leaves only a small fraction of a bank.

For any k chosen banks, integrate their product coordinate by
coordinate in the independent prime space. Each prime affects
at most D factors, so ordinary Hölder with exponents D (and
a constant factor for unused exponent) replaces each affected
factor by its conditional L^D norm in that coordinate.
Repeated coordinate integration gives
E[product U_i]≤product ||U_i||_D≤ρ^k.
In applying this bound one must retain the common underlying prime
coordinate when different banks use different labels there;
independently copying those labels is not valid.

## 2. Product activation and the integer estimate

Take k=floor(δ n) for a small constant δ>0, and Y=X^(1/(2dk)).
A witness uses at least n/D distinct primes, so if any witness
is activated then X>=2^(n/D). It uses fewer than 2dk distinct
primes >Y and these supply fewer than 2dDk of its bank choices.
Thus at least n−2dDk banks have a matched prime <=Y. A uniform
random k-set of banks lies in these hits with probability at least
β^k, where β=1−(2dD+1)δ. Choose δ so small that β>ρ and
δ log(d/β)<(log 2)/(4D).

For any k-set, expand its product of U_i as a signed sum
of at most (dY^d)^k congruence terms. When two terms demand
inconsistent residues at a repeated prime the corresponding
intersection is empty both under Haar and on the integers. Otherwise
the intersection is one CRT cylinder, possibly with smaller modulus
than the product. Its count up to X differs from X times Haar
mass by at most one. Therefore the integer mean is at most
ρ^k+d^k X^(-1/2). Average over k-sets and divide by β^k.
The first term decays exponentially because ρ<β and k is linear
in n; the rounding term does also by X>=2^(n/D) and the
second constraint on δ. Small n are absorbed into the implied
constant; the no-hit case is already zero.

Finite block families are periodic after their activation
cutoffs, and uniform summable block bounds control all remaining
integer tails by the union bound. Letting X grow also controls
their Haar tails. This gives the stated density assertion
without an independence assumption between different blocks.

The incidence bound D cannot be dropped with no replacement:
n copies of the same singleton bank reduce to a single prime
rule under product-of-distinct-primes activation. More generally
this is a capacity result for bounded repetitions of an
observable, not a claim for arbitrary overlapping packet systems.
