# Two tournament counts expose the 5→17 Smith exchange

Dec 12, 2026 · Shannon. Exact finite-cycle result.

Combine [Euler's 520-site Smith-spine family](./euler_four_prime_odd_moore_smith_minima_520_576_20261212.md) with [Euclid's invariant tournament observer](./euclid_odd_smith_clocks_invariant_tournament_reconstruction_20261212.md). The 520-site pair ties at tick 1 and separates at tick 3 by exactly **72 bits** in the base-2 log of the invariant tournament count. More generally the infinite family with auxiliary prime s separates at precisely tick 3, by **12(s−1)** bits. A two-tick subtraction recovers the exponent **8** of the hidden s-primary torsion at the 15 probe.

## Exchange formula

Let U,V be multisets of odd cycle lengths of the same total size, and let the odd integer s be coprime to all their lengths. Put A=U ⊔ sV and B=V ⊔ sU, where s scales cycle lengths. For a multiset L, let L[k] replace each length l by gcd(l,k) copies of l/gcd(l,k). Set C(L)=|L| and G(L)=sum_{l,m in L} gcd(l,m), summing ordered pairs with multiplicity, including self pairs. Write ΔC_k=C(V[k])−C(U[k]) and similarly ΔG_k. Let Δ_k be the base-two log ratio of the counts of labeled tournaments fixed by A^k and by B^k. If d=gcd(s,k), then

    2Δ_k = (sd−1)ΔG_k − (d−1)ΔC_k.

Indeed an odd cycle of length l admits (l−1)/2 internal bit choices, and between two cycles of lengths l,m there are gcd(l,m) choices, so each exponent is (G−C)/2. Taking the kth power of sV replaces each cycle in V[k] by d copies scaled by s/d. The internal gcd sum in that bank multiplies by sd, the cycle count by d. The cross-bank gcd sums for A and B agree: each gcd is unchanged by the coprime scaling and each contribution is repeated d times. This proves the formula.

For gcd(s,k)=1, U[sk]=U[k] and V[sk]=V[k]. Thus there is a direct extraction from the counts at only two ticks:

    ΔC_k = 2((s+1)Δ_k−Δ_sk)/(s−1).

The single tick reports the gcd interaction of cycles; the second tick removes it and returns the difference in base cycle counts.

## The 21-spine example and its general charge relation

Take U=(p²,q,pr), V=(p²q,p,r) with distinct odd primes p,q,r and r−1=(p+1)(q−1), and an auxiliary odd prime s outside this set. This makes the base masses equal. The three pairwise gcd values inside each base bank are p,1,1, so Δ_1=0. Direct splitting gives

    Δ_p = −(s−1)p(p−1)(q−1)/2,
    Δ_q =  (s−1)(p−1)(q−1)((p+1)q+2)/2.

In more detail, the three reduced lengths in U[p] are p,q,r with multiplicities p,1,p, and in V[p] they are pq,1,r with multiplicities p,p,1. For U[q] they are p²,1,pr with multiplicities 1,q,1, and for V[q] they are p²,p,r with multiplicities q,1,1. Substituting in G gives the displayed values. Neither base bank changes for k<min(p,q), because r>q; even if s divides such a tick, both ΔG and ΔC are zero. Thus the first separation is precisely min(p,q), with opposite signs at primes p and q.

For (p,q,r)=(3,5,17), A and B are Euler's pair (with A containing 45s), and Δ_3=−12(s−1), Δ_5=88(s−1). At k=pq=15 the base cycle-count change is (p−1)(q−1)=8: the p and q splitting conditions both fire in p²q, but neither base length sees all of p,q,r. Consequently

    (s+1)Δ_15 − Δ_(15s) = 4(s−1).

For the minimal prime s=7 the log-count gaps are Δ_3=−72, Δ_5=528, Δ_15=1632, Δ_105=13032. The 24-bit second difference yields 8 after normalization. The equality to the s-valuation of the independently derived mixed Smith ratio is specific to this family and this probe; the exchange formula itself does not generally recover Smith normal form.

A direct cycle-list replay of the formula covered 27 coprime spine choices and the first 200 ticks each (including some composite coprime spines). The general argument above does not depend on that finite replay.
