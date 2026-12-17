# One shell read per carry digit; sharp fault budgets at prime-power width

Let K_w(j;m) be the coefficient of z^w in (1−z)^j(1+z)^(m−j). This extends [Cauchy's cubic/quartic modular digit law](https://github.com/eliottcassidy2000/math/blob/347911a12cfafd46be8f4856253defedef6addcb/research/gilbreath-krawtchouk-quartic-sextic-septic-triangular-shell-classification.md). All reports below are field values mod an odd prime p at literal distinct weights (not linear combinations). The target is a carry in j+(m−j), not recovery of j or a statement about consecutive primes.

## Local adjacent-degree theorem and a single-digit test

For digits a,b∈[0,p−1] put s=a+b and t=s mod p, and let L_c=[z^c](1−z)^a(1+z)^b. If t≤p−2 then
```
L_(t+1) = (−2)^(t+1) binom(a,t+1) mod p.
```
Expand (1+z)^s(1−2z/(1+z))^a. All terms with an expansion index u≤t have the factor binom(s−u,t+1−u), zero mod p by its least digit. Only u=t+1 remains. This is zero exactly when there is no carry: in the no-carry case a≤t; with a carry a≥t+1. If t=p−1 a carry is impossible for two digits.

For every 1≤r≤p−2, the two adjacent reads L_r,L_(r+1) are both zero exactly when the integer total s<r. The forward implication follows from the recurrence (c+1)L_(c+1)=(b−a)L_c−(s−c+1)L_(c−1), obtained by differentiating the generating polynomial. If t≥r, descend to L_0=0, a contradiction. If t<r, descend to L_(t+1)=0 (immediate if r=t+1), which rules out a carry by the single-digit formula. The converse is polynomial degree.

On a width m, test digits from low to high. Once lower carries have been excluded, the factors in the Frobenius product below p^i have total degree <p^i and cannot contribute to a coefficient at a positive multiple of p^i except by their constant term. Thus with m_i=t the one weight (t+1)p^i detects the first carry, and a digit t=p−1 needs no read. The simultaneous zero condition for adjacent reads r p^i,(r+1)p^i on a low prefix is exactly that all digit sums there are <r. The one-read carry bank lets one separate the known m_i<r cutoff from the unknown carry. If a weight is outside 0,…,m, that known zero need not be physically read.

## Sharp physical banks when m=p^k

Here only j=0,m have no carry, and either has zero at all interior weights. Let an interior shell j have first nonzero digit at i=v_p(j). Up to i there was no carry, and at i its local digit sum is exactly p. For local degree c, L_1=b−a≠0 and 2L_2=(b−a)^2 mod p. Reciprocity gives L_(p−c)=(−1)^a L_c. So **every** interior shell differs from the clean zero word at the weights c p^i with c∈{1,2,p−2,p−1} (remove duplicates). At p≥7 with −2 nonsquare, 6L_3=(b−a)((b−a)^2+2) is also nonzero, giving the extra pair {3,p−3}.

For necessity choose the rival j=2p^i, compare to j=0, and write y=z^(p^i). Mod p the rival polynomial is
```
(1+z^m) (1−y)^2/(1+y)^2.
```
The rational formal series has coefficient 4(−1)^c c at y^c for c≥1. Hence the rival differs from the clean word at precisely the interior weights with valuation i. The endpoints 0,m agree (j is even). These k separating sets are disjoint. This proves that at least k weights are needed even adaptively without faults: apply the bound along the all-zero interior transcript. The k weights p^i suffice.

More generally let t reports be arbitrary lies and s be flagged erasures, and put D=2t+s+1. A fixed bank needs distance at least D between opposite answers: otherwise erase s differing coordinates and split the remainder between two possible faulty transcripts (use only as many erasures as needed). Thus it must put D weights in each valuation class. Using any D from the guaranteed c palette in every class attains the bound exactly, with total **Dk**. This proves the sharp count through D=2 at p=3; D=4 for all p≥5; D=6 when p≥7 and (−2/p)=−1. For p=3,5,7 the respective ranges are complete: there are only p−1 interior weights of valuation k−1, and the identified rival is indistinguishable under the prescribed faults when D>p−1, even on the full board. The noisy lower bound here is for fixed banks; the clean adaptive bound is separate.

A direct polynomial-multiplication replay checked the local relations for p=3,5,7,11,13, and the lower support and upper clean/fault palettes for p=3,5,7 and k≤3 (7,562 comparisons). No number-theoretic occurrence of a prime-gap stencil is inferred from these modular shell identities.
