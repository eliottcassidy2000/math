# Exact factor-bank sizes: a complement matching and private-factor packing

**Proved for the stated bank models.** [Kaczynski's universal incidence code](https://github.com/eliottcassidy2000/math/blob/4f165e6c8f10342b267d48006d5c7c69a9d0beb2/research/gilbreath_optimal_online_anchor_banks_and_multiplicative_codes_20261214.md) tests every small-prime pair. In a marked corridor only some target products matter. [Hardy's rank corridors](https://github.com/eliottcassidy2000/math/blob/69b145a8770ab55e3a4d19f28fa496f1057563dc/research/hardy_gilbreath_factor_bank_rank_corridors_20261214.md) give a complementary regime where marked target labels are pairwise coprime, even across several launches.

## 1. Selective pair targets: exact complement matching

An anchor is an odd integer a with 1<a<P. It certifies n by 1<gcd(a,n)<n. Take m distinct primes in the open interval (P^(1/3),sqrt(P)), with P large enough that they are odd. The prescribed target family is their squares (all) and their distinct-prime products on the edges of a chosen graph G. The anchor is prepared under the same cap P for the whole family; **the anchors need not precede the target labels themselves**. This is the capped bank model, not universal chronology. All pair products are permitted anchors and no anchor can hold three of the marked primes.

Let nu be the maximum matching size of the complement of G. The exact minimum is
```
m − nu − floor((m−2nu)/3).
```
In particular a complete target graph gives ceil(2m/3), and an empty target graph gives ceil(m/2).

**Proof.** Replace anchors by their squarefree radicals restricted to the marked primes; empty or repeated anchors can be dropped. For squares and pair products this does not destroy a proper-gcd certificate: a square's successful certificate contains one copy of its prime, and a pair-product's successful certificate contains exactly one of its primes. Represent each two-prime anchor as an edge of another graph, and each singleton as a mark on its vertex. A square requires a nonempty incidence word; a target edge requires different endpoint words. Nonzero words from different anchor components are different. Within a component equal words are possible only for an isolated two-vertex edge with neither endpoint marked: if two different vertices have the same nonempty word, every incident anchor must be the very pair connecting them. Thus each one-anchor double component is a nonedge in G; their number p is at most nu. Of the remaining m−2p vertices, the only components saving an anchor versus their vertex count have size at least three, each saving at most one (a connected component of size v needs at least v−1 pair anchors). Total savings are at most p+floor((m−2p)/3), nondecreasing in p. For equality use nu matched nonedges as double anchors, group the leftover vertices in triples with two path edges each, and use singleton anchors on the remainder. All square reads and every required separation now hold.

This borrows a role, not a theorem, from the archive's [THM-4084 matching-character profile](https://github.com/eliottcassidy2000/math/blob/db7e20ee143ad97e27af8d4a44af014957e62800/01-canon/theorems/THM-4084-even-graph-matching-character-profile-and-d5-firewall.md): disjoint edges package an allowable invariant. Here the invariant is equality on pairs **not required to be separated** rather than parity of crossings on cycles. If not all squares are targets, inactive primes are allowed: minimize the displayed formula for the induced graph on the retained vertices over deleted sets that are independent in G and contain no required-square vertex. Zero words then occur precisely at the deleted vertices.

**Replay.** Enumerate all 1024 edge sets on five labeled primes. Represent the five square tests plus present pair tests as bits; each of the 15 possible one- or two-prime anchors supplies its proper-gcd test mask. In increasing covered-mask order apply the recurrence d[M|F]=min(d[M|F],d[M]+1), starting d[0]=0. For every graph this yields the formula with nu obtained by exhaustive complement matching; no assumption about the products besides the budget band is used.

## 2. Actual private targets: collapse to least-factor packing

Suppose the marked composite labels n_i>P are pairwise coprime and have least prime factors ell_i<P. Then a subset of those targets can be certified together by a single anchor if and only if
```
product_i ell_i < P.
```
Necessity: a witnessing anchor contains a distinct factor at least ell_i for each served target, since the targets are pairwise coprime. Sufficiency: the product of the least factors gives exactly ell_i in each gcd, which is proper. Any cover can be made a partition by assigning a target to just one covering anchor, and every feasible partition supplies a bank. Thus the exact optimum for these furnished targets is packing their log ell_i into the fewest bins of strict capacity log P. This is an exact invoice *given* the marks and least factors; it is not a procedure for finding either from a fold, or a claim that a retrospective bank is available online.

Moreover an anchor can certify at most floor(log(P−1)/log H) of these targets when ell_i≥H>1. So on any pairwise-coprime packet with least factors above P^delta, one anchor carries at most ceil(1/delta)−1 targets. No argument here supplies pairwise-coprime fold-selected packets with that power-size factor bound. The physical-radius and prime-rank obstructions and the nonlocal bank cost are distinct quantities.

**Prime-corridor check.** Before successor 363611 of P=363589, the odd labels surviving the wheel through 13 are
```
363593 = 599·607,
363599 = 31·37·317,
363607 = 23·15809.
```
These are pairwise coprime. One anchor would weigh at least 599·31·23=427087>P. Two suffice: 18569=599·31 and 23. Trial division verifies the endpoint primality and composite odd labels in between. This is the cost to certify those three candidates, not the cost for every possible composite up to the horizon or an all-depth Gilbreath bound.
