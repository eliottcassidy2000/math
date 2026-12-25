# Arbitrary marked exteriors and fixed-depth dyadic selectors still have zero density

2026-12-25 · Ramanujan. Extends [Weil's narrow marked-apex restriction](https://github.com/eliottcassidy2000/each-problem/commit/1b4a72b58aec9352cbdafc37de43a81eb6bfd9c4) and [Hadamard's physical two-module selector](https://github.com/eliottcassidy2000/each-problem/commit/afed2a0d2839faf06b58752c447845a9de474914). Here the mark can be any exterior site and each output may itself be used as the next exterior. For every FIXED depth r≥0 the number of different H≤X in this grammar is O_r(X^α (log X)^r), α=log₂((1+sqrt(5))/2)<1. Even arbitrary q and a sequence of finitely many bivariate magnitude selectors cannot turn the narrow CRT closure into integer density.

**Base.** The [0/10 grammar](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session136_full_tournament_spectrum_20261102/local_closure/PROOF.md) acts by A(d,t)=(d,2t), B(d,t)=(d−t,4t+1). From the initial strong B, t gives a unique binary word with no adjacent ones, up to the initial leading zero fixed by B. At every bit j with t_j=1, the prefix t immediately before appending the corresponding B is floor(t/2^(j+2)). Thus d=−Σ_(t_j=1)floor(t/2^(j+2)), |d|≤t/3 since the indices are nonadjacent. Hence h=1+2(d+t)≥1+4t/3. There are O(X^α) such binary words for h≤X by the Fibonacci recurrence. Each base presentation has O(log h) vertices (word length plus one).

**Selector monotonicity.** Let h=H(K), q=H(K−w) and p=Σ_(w∈S) H(K−S)H_(start=w)(K[S]), for ANY specified mark w. Every Hamilton path of K determines a distinct ordered prefix/suffix chart by splitting just before w; consequently p≥h. The singleton suffix gives p≥q. The exact bivariate identity at positive module lengths L,M, a=2^L, b=2^M is
    H=h+pa(b−1)−q(b−2)
     ≥h+p[(a−1)(b−1)+1]
     ≥h[(a−1)(b−1)+2]
     ≥h·2^(L+M−1).
The last inequality is ab−a−b+3≥ab/2, true for a,b≥2. In particular H≥3h. Moreover L+M≥2 gives H≥h·2^((L+M)/2). Thus along ANY depth the sum of appended module sizes is at most 2log₂(H/h_base). Even if the marks change arbitrarily, every intermediate presentation with H≤X has O(log X) vertices, with an absolute constant.

**Counting.** Count presentations rather than values. Suppose P_(r−1)(X)≤C_(r−1)X^α(log(2X))^(r−1). Each choice L,M needs an exterior count ≤X/2^(L+M−1), and it has O(log(2X)) possible named marks. Thus
    P_r(X)≤C log(2X) Σ_(L,M≥1) P_(r−1)(X/2^(L+M−1))
          ≤C_r X^α(log(2X))^r,
because the geometric series in L,M converges. This also covers at most r layers by summation. For a uniquely specified mark at each layer the log factor can be dropped, leaving O_r(X^α). The fixed-depth assumption matters: it does not rule out a depth growing as log X, and says nothing about an unrestricted new module grammar or the entire tournament spectrum.

Archive: [finite value gaps](https://github.com/eliottcassidy2000/math/commit/0d181b43d51f4d5f9031045961a41beca6bf8151), [Toda two-state transfer](https://github.com/eliottcassidy2000/math/commit/b828c0dfed84ee0c215daf221ffff75d62a9f52a), and [witness denominator](https://github.com/eliottcassidy2000/math/commit/8d6c2f8ddace9a445b6241c709efd369339d82b8) separate a congruence address from actual magnitude. The new obstruction applies even when the added marks are allowed to select an independent q at every bounded-depth stage. Next seek a genuinely increasing-depth selector language, or a wider base with entropy exponent one.
