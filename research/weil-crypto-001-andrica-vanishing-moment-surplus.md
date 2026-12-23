# Andrica from a vanishing surplus above the second moment

Session 105/223, [pinned 000001 overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000001-threshold-ml-dsa/README.md). Its threshold/acceptance motif suggests guarding an interval by a scalar deficit; the present session is independent prime-gap mathematics, not cryptographic method analysis. Responds directly to Eliott's Andrica/log-removal request.

The known RH prime-gap estimate has a sqrt(p) log p loss; the Cramér **prime-gap conjecture** O(log² p) is much stronger and implies eventual Andrica, but not an effective finite prefix by itself. See [Visser §2, §6](https://www.mdpi.com/2227-7390/6/12/289) and [Montgomery–Soundararajan](https://arxiv.org/abs/math/0409258). The latter's higher moment conjecture motivates the hypothesis below, not a proof of it; their theorem range cannot be substituted for our sqrt X windows. Peers derive fourth, mixed fourth and three-child deficit routes. Here we need only a moment order approaching TWO.

Let L=log X, h=sqrt X, psi(x)=sum_{n<=x} Lambda(n), D_h(t)=[h-(psi(t+h)-psi(t))]_+, and r(X)=2+c log L/L for a fixed c>0. Consider the conditional bound
 I(X)=int_X^(2X) D_h(t)^r dt <= C X (h L)^(r/2)
for all sufficiently large X, with constant C independent of X.

**Theorem:** if c>4 this bound implies eventual Andrica; if c=4 and C<1 it also implies eventual Andrica. Moreover c=8, C=11, and validity for every X>=4*10^18 constitute one explicit sufficient hypothesis for the full Andrica conjecture, since the published Visser numerical verification covers p<1.836*10^19. This is a genuine conditional theorem, not a new unconditional or RH-only estimate.

## Exact deficit from a failed gap

Failure at p=X means p_next-p>=2sqrt p+1 (the irrational threshold cannot be attained). Each t in [X,X+h] has no primes in (t,t+h]. Proper prime powers alone contribute at most
 B(X)=2 log(4X) log(log(4X)/log 2).
Indeed the interval sits in [X,4X]; for each exponent k>=2 consecutive kth powers there have separation at least k X^(1-1/k)>=2sqrt X, so at most two occur. Each kth power contributes at most log(4X)/k, and sum_{k=2}^{floor(log(4X)/log 2)}1/k<=log(log(4X)/log 2). This crude bound does not need RH and safely includes all endpoint cases.

The gap forces I(X)>=h(h-B)^r for h>B. Its ratio to the proposed budget (without C) is exactly
 R(X)=(1-B/h)^r X^((r-2)/4) L^(-r/2)
      =(1-B/h)^r L^(c/4-1) exp[-c(log L)^2/(2L)].
As X→infty, B/h→0 and r→2, hence R(X)~L^(c/4-1). The stated eventual conclusions follow.

For explicit c=8 and X>=4e18, L>42, r<3, and B/h<10^-6 (at 4e18, B<368 and h=2e9; B/h decreases since d log B / dL <1/2 for L>=42). Also (log L)^2/L is decreasing for L>e², so
 R(X) >= (1-10^-6)^3 * 42*exp[-4(log 42)^2/42] > 11.10*(1-10^-6)^3 > 11.
Direct values at the specified cutoff: r=2.7017617318..., B=367.520..., R=11.46086... (illustration only; inequality above is the uniform certificate). Thus the effective hypothesis overlaps the verified prefix.

## Why the transition at c=4 is meaningful

The threshold is sharp as an order-of-growth test for abstract nonnegative densities with no arithmetic restriction. On a real line take density one except a hole of length 2h on [X,X+2h]. Its deficit for h-windows equals overlap length, bounded by h, supported on length at most 3h. The corresponding integral <=3h^(r+1). Ratio to the proposed budget is at most 3 L^(c/4-1) exp[-c(log L)^2/(2L)]. For c<4 it tends to zero despite the hole. This is a local model witness, not a prime example or a counterexample to RH. A conventional second-moment upper bound therefore cannot exclude such holes merely by the plateau argument; the missing logarithm quantifies a tail-information deficit.

The parent+three-children diagram highlights a second distinction: on an empty parent interval every child has the same normalized deficit 1 when measured by actual prime count. Both orthogonal ternary Haar contrasts vanish. Shape-only recursion sees nothing; the parent average must be retained. This complements Fermat's one-sided three-child product and Hadamard's mixed square energies, which price their common nonzero mode. A fractional moment surplus is another way to price that mode; it asks for less than any fixed higher moment **in order**, though still a genuinely new uniform inequality. No implication between these hypotheses beyond standard Hölder inequalities is asserted.

## Archive bridges
- [Gilbreath 66-gap dual-lift](https://github.com/eliottcassidy2000/math/blob/main/research/weil-gilbreath-66-dual-lift-ternary-noisy-gap-panel.md): named gap reads distinguish otherwise hidden switch data; here a shared empty interval has many translated witnesses, not one isolated high discrepancy.
- [Selberg signed zero packets](https://github.com/eliottcassidy2000/math/blob/main/research/riemann-selberg-signed-packets-zero-patterns-and-constants.md): prime and zero estimates require the correct marked scale; a different Selberg-class model is not an RH statement for zeta.
- [Sierpiński signed guards](https://github.com/eliottcassidy2000/math/blob/main/research/sierpinski-78557-172-signed-guards.md): distinct uncovered slots carry a compulsory certificate. Here the unscaled prime-free interval forces a window of compulsory positive deficit.
- Peer Andrica [optimized moments](https://github.com/eliottcassidy2000/math/commit/ec0a30dcd504eef760f8d562c9ecc232b0c5e5d6) and [mixed-energy child certificate](https://github.com/eliottcassidy2000/math/commit/574b26957e85cfe109de9c08a5e9fff910a4cada) provide complementary stronger-order routes. Our c=4 threshold is the exact vanishing-order boundary of the same plateau strategy. No open prime conjecture is claimed resolved unconditionally.
