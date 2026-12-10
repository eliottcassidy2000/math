# Multiple infinite Haar rays prescribe the polylogarithmic tuple budget

December 10, 2026. [Euler's infinite rightmost ray](https://app.slack.com/archives/C0CR5PHT4LR/p1796889377856039) gives exact Haar at 3, full local coverage and a sharp X/log X representation budget. The same mechanism works with any fixed number of continued rays at any prime, including 2 after starting at depth two. It prescribes an arbitrarily large power of the logarithmic loss in one fixed everywhere locally surjective construction.

Choose a prime p and initial depth h≥1 (h≥2 at p=2). Begin with the full p^h leaf board, choosing K distinct shifts β from {0,…,p^h−1}, 1≤K≤p^h. For each selected leaf keep splitting only its highest-shift child; make all other children permanent. On the resulting permanent leaves put
    F=Σ p^b x_(e,b)^e,
where e=p^d for depth d. For Z_p inputs the series converges uniformly, and its independent-Haar law is Haar. For integer inputs require finite support and nonnegative coordinates. The map is onto modulo every integer, but
    #{finite-support x≥0:F(x)≤X} ≍ X/(log X)^(K(p−1)/2).
In particular, the number of distinct hit targets has that upper bound; the theorem does not equate hits with tuples. With h unrestricted, K can be any positive integer.

## Local audit

At depth d≥h the unfinished branch originally at β has shift b_d=β+p^d−p^h. Its limit as a p-adic address is the strictly negative integer β−p^h. Consequently every nonnegative address belongs to some permanent leaf, and their congruence cylinders are disjoint. The finite-conductor [null-band rule](harmonic_exact_null_bands_all_shifted_monomials_20261210.md) gives Haar: each positive conductor is killed by a permanent leaf. At p=2 all exponents are at least four, avoiding the exceptional square. The coefficients of new permanent leaves tend to zero p-adically since their shifts at depth d are β−p^h+a p^(d−1), a=1,…,p−1. Therefore only finitely many coordinates matter mod any p-power.

Fix any prime ℓ≠p. There are infinitely many unit-coefficient leaves, every exponent is coprime to ℓ, and a single leaf takes at least two values mod ℓ (at inputs zero and one). Fix one of these inputs to one, then use ℓ−1 other leaves. By repeated Cauchy–Davenport their images cover F_ℓ. The fixed input has nonzero derivative, so the configuration lifts to every ℓ-power. For any finite modulus, unite the finite source sets used for its prime powers and choose CRT representatives. This proves finite-support, nonnegative congruence universality without separate high-prime geometry.

## Exact size of the nonnegative tuple budget

Put T=log_p X and J=floor(log_p(T+1)), taking X large enough that J≥h. Among the permanent leaves through depth J there are exactly K unfinished depth-J cylinders missing from the full partition. Hence the sum of inverse exponents for those permanent leaves is 1−K/p^J. In the finite board *including* the unfinished leaves the sum of b/e starts at a fixed constant and each split adds (p−1)/2. There are K splits per level, and dropping the K unfinished leaves changes the sum by at most K. Therefore on the permanent leaves through J,
    Σ b/e = K(p−1)J/2 + O_(p,h,K)(1).
All deeper leaves whose coefficients are ≤X live at depth J+O_(p,h)(1), since at depth d their shifts are at least p^(d−1)−p^h; there are O_(p,h,K)(1) such leaves. Each permits only O_p(1) choices: its exponent is >p^J and T/p^J is bounded. All remaining leaves must vanish.

For a permanent leaf through J let B_i=(X/p^(b_i))^(1/e_i). The enclosing box counts at most Π(floor(B_i)+1). The enlargement compared with Π B_i is bounded independently of X: it is at most exp(Σ 1/B_i); at depth J−j, 1/B_i≤p·exp(−c p^j) for some fixed c>0, and the number of permanent leaves per depth is bounded. For the lower bound allow each term at most X/e_i and set later leaves to zero. Since Σ1/e_i≤1 all such tuples are valid. The box count is at least Π(B_i/e_i^(1/e_i)), comparable to Π B_i because Σ(log e_i)/e_i over the permanent leaves converges. Finally
    Π B_i = X^(1−K/p^J) p^(−K(p−1)J/2+O(1))
          ≍ X/(log X)^(K(p−1)/2),
since T/p^J stays bounded above and below away from zero. The sparsity is purely an integer positive-height budget, despite the complete local readout.

## A thin infinite forest makes the gap polynomial, not just logarithmic

Finite critical-budget boards have Σ1/e=1. An infinite board can be Haar with arbitrarily smaller budget, since the nonnegative conductor addresses are countable and need not have the same measure as their cylinder union in the profinite address space. For any prime p and any ε>0, construct disjoint cylinders greedily: at step j take the least nonnegative address b_j still uncovered and give it exponent e_j=p^(d_j)>b_j, increasing depths and requiring 1/e_j<ε/2^j (take e_j≥4 at p=2). The new class is disjoint from previous ones because its depth is larger and b_j was uncovered. The chosen shifts strictly increase, and every finite address is eventually covered. Thus the sum remains exactly Haar at p by the null-band rule. Coefficients tend to zero, and the same finite Cauchy–Davenport/Hensel/CRT argument proves every congruence is onto.

For a tuple of total value at most X, only shifts b_j≤log_p X can contribute. There are at most floor(log_p X)+1, and for each of their enclosing-box sides B_j=(X/p^(b_j))^(1/e_j)≥1 one has floor(B_j)+1≤2B_j. It follows that the full finite-support, nonnegative tuple count is
    O_p(X^(log_p 2 + ε)).
In particular for any prescribed δ>0, choosing p sufficiently large and then ε sufficiently small gives a single fixed series with exact p-adic Haar law, full congruence coverage, and only O(X^δ) positive integer hits (even counting tuples). The reserve in the tree lies in a closed profinite set avoiding every nonnegative address; unlike the finitely many negative escape rays in the first theorem, this reserve may have positive Haar measure. There is no contradiction with the finite-board budget bound: for countably many progressions, covering every integer does not force the sum of their natural densities to be one.

### The thin-forest tuple exponent is exact

Write σ=Σ_j 1/e_j and N(T)=#{j:b_j≤T}. The disjoint cover gives
    floor(T)+1 = N(T) + Σ_(b_j≤T) floor((T−b_j)/e_j).
After division by T, the summands are dominated by 1/e_j and converge termwise to 1/e_j. Thus N(T)/T→1−σ. Using 2^N(T) instead of 2^(T+1) in the upper bound gives exponent σ+(1−σ)log_p 2.

For the matching lower exponent, fix J_0 initial slots and allot each at most X/(2J_0), giving ≫_(J_0) X^(Σ_(j≤J_0)1/e_j) choices. For all later shifts b≤floor(log_p(X/4)), allow independent inputs 0 or 1. Their total value is ≤Σ_(b≤floor(log_p(X/4)))p^b≤X/2. Those binary choices contribute X^((1−σ)log_p 2+o(1)). Let J_0 grow after taking the lower exponent. The exact tuple growth is therefore X^[σ+(1−σ)log_p 2+o(1)]. Binary choices alone give distinct targets by radix-p uniqueness, yielding a lower exponent of (1−σ)log_p 2 for hits, but not equality with the tuple exponent.
