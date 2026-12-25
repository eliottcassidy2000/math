# Sharp asymptotic Perron-loss constant for tournament score variance

2026-12-25. This strengthens the [exact score-resolvent formula](https://github.com/eliottcassidy2000/each-problem/commit/a6a140a0959295cff8db6d818f65649bbf50527c) and repairs the quantitative loss bound following the [March S46 spectrum audit](https://github.com/eliottcassidy2000/math/commit/6af63062d01e3c960178d0ef97a66b715703ddae). The sharp constant is achieved asymptotically by retaining the *named Fourier port* of a perturbed regular carousel, not by minimizing a scalar score norm.

Let A=(J−I+S)/2 be any n-vertex tournament adjacency, S skew with entries ±1 off-diagonal, s=S·1 its signed score vector, ρ the Perron root, m=(n−1)/2. Put Λ_n=cot(π/(2n)). Then for every n≥2,

    m−ρ ≥ ||s||²/[2(n²+Λ_n²)].                         (1)

Consequently n²(m−ρ)/||s||² for nonregular tournaments has an asymptotically sharp universal lower bound

    c*=1/[2(1+4/π²)] = 0.3557997808....

There are actual tournaments tending to this ratio along odd n→∞. This improves the coarse 1/6 coefficient in the previous note; it is unrelated to Hamilton extremality.

## 1. Universal skew norm (elementary sorted-phase proof)
For any complex vector z, write its entries as r_j exp(iθ_j). The Rayleigh quotient of iS is bounded in absolute value by 2Σ_(i<j)r_i r_j |sin(θ_i−θ_j)|. Change each entry's sign, if necessary, to bring arguments into [0,π); then sort by increasing argument. This leaves the last expression unchanged. On that sorted vector the transitive skew matrix S_tr (all +1 above diagonal) makes all cross terms of iS_tr have the same sign. Therefore |z*iS z|≤||S_tr|| ||z||². Since iS is Hermitian, ||S||≤||S_tr||.

The transitive eigenvector recurrence follows by subtracting successive rows of S_tr z=λz: (λ+1)z_(j+1)=(λ−1)z_j. Nonzero eigenvectors are geometric with ratio r=(λ−1)/(λ+1) and the endpoint condition r^n=−1. Substitution gives the eigenvalues i cot((2k−1)π/(2n)), k=1,...,n (up to ordering/sign). Thus ||S_tr||=Λ_n. Its compression K to the orthogonal complement of constants has ||K||≤Λ_n.

## 2. Optimize the resolvent bound including far-from-regular cases
The cited score-resolvent identity, with x=ρ+1/2∈[1/2,n/2], gives
    m−ρ ≥ x||s||²/[4n(x²+Λ_n²/4)].
For x≥Λ_n²/(2n), this factor is at least its value at x=n/2: subtract the two rational expressions and factor the numerator as (n/2−x)(xn/2−Λ_n²/4). This is precisely (1).

For x<Λ_n²/(2n), use the exact score census
    ||s||² = n(n²−1)/3 − 8 c_3
where c_3 is the number of cyclic triangles. Indeed Σ binom(outdeg,2)=binom(n,3)−c_3 and the relation follows by expanding s_i=2 outdeg_i−n+1. The right side of (1) is therefore at most n/6. Meanwhile m−ρ=n/2−x>(n²−Λ_n²)/(2n)>n/6, using Λ_n<2n/π and 4/π²<2/3. This covers all n, including reducible tournaments. Regular boards have zero on both sides.

## 3. Asymptotically sharp actual boards
Use odd n and the standard carousel S_0: i beats i+1,...,i+(n−1)/2 mod n, so S_0·1=0. Let f_i=cos(2πi/n), with sum zero and ||f||²=n/2. Fourier diagonalization shows −S_0² f=Λ_n² f: on the first complex Fourier mode the eigenvalue is i·2Σ_(j=1)^((n−1)/2) sin(2πj/n)=i cot(π/(2n)), by the finite sine sum. The real cosine/sine plane lies in 1⊥.

Independently flip each unordered arc ij with probability
    p_ij=ε_n [2+(S_0)_ij(f_i−f_j)],
where ε_n=n^(-1/3)/4 (for large n the probabilities are between zero and one). Symmetry of the bracket under i↔j makes this well-defined for unordered pairs. The expected signed new score is exactly
    E s_i=−2Σ_j (S_0)_ij p_ij=−2 ε_n n f_i.
Its aggregate variance is O(ε_n n²) since every individual flip changes a score by ±2. Compared with the squared signal norm 2 ε_n² n³, this is negligible because ε_n n→∞. Markov gives s/||s||→−f/||f|| in probability (in the corresponding n-dimensional spaces). The expected number of flips is O(ε_n n²); since a flip changes two entries by magnitude 2, ||S−S_0||_F/n=o_P(1). Each vertex has O(ε_n n) incident flips in expectation, and a union bound of binomial Chernoff estimates shows the maximum is o(n) with high probability. Consequently ρ/n→1/2 by minimum and maximum row sums. Thus the compressed K/n is o_P(1) in operator norm from S_0/n restricted to 1⊥.

Normalize the resolvent exactly:
    n²(m−ρ)/||s||²
       = (x/n)/4 · (s/||s||)^T [(x/n)² I−(K/n)²/4]^(-1) (s/||s||).
Here x/n→1/2, so all inverse operators stay uniformly bounded. The resolvent identity controls the norm error from replacing K by S_0 and x/n by 1/2, and the unit score port may be replaced by −f/||f||. On this port (−S_0²)/n² has eigenvalue Λ_n²/n²→4/π². The ratio therefore converges in probability to (1/8)/(1/4+1/π²)=c*. In particular actual deterministic realizations exist along every sufficiently large odd n. This is an asymptotic sharpness construction, not equality at a finite nonregular board.

## Numeric replay (illustration, not a proof assumption)
Independent deterministic seeded draws with ε=0.3 n^(-1/3), power iteration on the literal adjacency (60 iterations), and explicit cosine-score projection give:
[
  {
    "n": 101,
    "ep": 0.064419022442897,
    "flips": 665,
    "rho": 49.51852556209687,
    "ratio": 0.44520673867384336,
    "fourierFraction": 0.6550461581444507,
    "bound": 0.3558163273438588
  },
  {
    "n": 301,
    "ep": 0.04476436444538695,
    "flips": 4078,
    "rho": 149.35544953109314,
    "ratio": 0.41793281971709434,
    "fourierFraction": 0.7890197553902762,
    "bound": 0.3558016434518779
  },
  {
    "n": 1001,
    "ep": 0.029990006661485803,
    "flips": 29911,
    "rho": 499.2269392324231,
    "ratio": 0.3942344731239334,
    "fourierFraction": 0.889895888057061,
    "bound": 0.3557999488832725
  },
  {
    "n": 2001,
    "ep": 0.023807048599213062,
    "flips": 95209,
    "rho": 999.0593306496579,
    "ratio": 0.38506753120246856,
    "fourierFraction": 0.9257444518019206,
    "bound": 0.3557998225846637
  }
]
The exact proof is the sorted-phase norm, score census, resolvent and concentration argument above, not the numerical trend.

Archive comparison: the [single-node resolvent](https://github.com/eliottcassidy2000/math/commit/d7a9b3f53d112734c2dca2e5dc777a00faea47d0) and [marked eigenvector taxonomy](https://github.com/eliottcassidy2000/math/commit/7a84521cb023192a10b420d1c0a0e8255c7d7ed6) motivate retaining the score projection. This sharp variational constant explains why near-regular perturbations of circular tournaments, rather than strongly biased transitive boards, govern the worst relative Perron loss. The universal upper envelope and finite equality classes remain separate.
