# Biased Markov cooling: the carry test survives negative correlation

In [Hardy's Markov endpoint model](https://github.com/eliottcassidy2000/math/blob/af81b4d314fbe536662d333f52c655c8d60e2b8d/research/hardy-gilbreath-markov-endpoint-cooling-shifted-carry.md), endpoint locations are iid and the labels within each endpoint run form a fresh stationary binary Markov chain. Assume strictly positive transitions and biased stationary labels. The fair no-ceiling limit occurs iff popcount(t+e)→∞ for every fixed e≥0, **also when the chain has negative correlation**. The finite packet process limits have the same signed-offset representation as for [iid labels](https://github.com/eliottcassidy2000/math/blob/639c579b8ded05af74567468343c87e75abe8e7e/research/gilbreath-iid-cooling-complete-subsequence-classification.md), except that the effective inputs are XORs of entire independent stationary chains, not independent bits at successive positions.

This uses absolute mixing bounds before extracting the limiting moments. Individual biased-chain expectations at finite t need not all be nonnegative.

## Packet extraction for either sign

Write μ=E((-1)^X)≠0 and λ for the second eigenvalue, with |λ|<1. Hardy's conditional-mean bound uses only strict positivity: any input-spin character of weight m has absolute expectation ≤ρ^ceil(m/2) for a constant ρ<1. This follows by conditioning away from a nonadjacent subset of at least half the tested sites, whose spins are conditionally independent. Thus the Pascal weight estimate proves the sufficient carry condition for all signs of λ.

If the condition fails, extract a subsequence with bounded popcount(t+e) for some fixed e. The finite stable occupied binary positions and the divergent ones give t=s+2^k u, k→∞, with fixed integer s and fixed popcount(u)=w≥1. Let Y be the sitewise XOR of 2^w independent copies of the original stationary chain.

* For s≥0 the packet limit is D^sY, with D=1+shift. Indeed each fixed character of D^tX is a product on 2^w translated copies of the finite support of D^sA, separated by at least 2^k−O(1). Finite-state mixing makes these copies independent in the limit.
* For s=−d<0, tests divisible by (1+X)^d reduce to exactly the same separated-copy calculation with the quotient. Tests not divisible by (1+X)^d have weight tending to infinity: if their vanishing order is a<d, t+a has a growing run of low ones. The conditional-mean bound kills those moments. Thus the first d outputs are independently fair and independent of the order-d difference process, which has law Y.

This also exhausts all possible nonfair packet limits: convergent packets violating fairness must have some character that stays away from zero and therefore a bounded popcount subsequence. Conversely each signed s and w can be realized with u fixed of weight w.

## Nonnegativity and strict nonfairness emerge in the limit

Every limiting character is either zero or the **even power** 2^w of a real stationary-chain expectation. This gives nonnegativity in the limiting all-zero packet formula, even for an antiferromagnetic chain.

At negative offsets choose the test A=(1+X)^d. Its limit is μ^(2^w)>0. At nonnegative offsets choose A=(1+X)^e with s+e=2^j for any sufficiently large j≥1. The single unshifted input character is then a pair of spins distance 2^j apart, with expectation μ²+(1−μ²)λ^(2^j)>0. Its even power is nonzero. Thus at least one packet size has all-zero probability strictly above the fair probability, and none has a smaller one. The geometric run mixture gives that size positive mass. Along this subsequence the rare-run renewal formula gives a no-ceiling limit strictly above the fair one, so the carry condition is also necessary.

The biased hypothesis matters: μ=0 permits powers of the correlation to vanish on the particular tests above, and Hardy's symmetric model instead shifts the carry test by one tick. None of these laws is a model of the actual distribution of consecutive-prime gaps.
