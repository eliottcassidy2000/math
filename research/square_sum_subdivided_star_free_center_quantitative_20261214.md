# A quantitative approach to the free-center square-sum star optimum

Let H(r) be the minimum largest positive label in an induced square-sum subdivided r-star, with its center free. Then
```
r²−O(r) ≤ H(r) ≤ r² + O(r²/(log log r)^(1/3)).
```
This combines the [free-center averaging and prime-multiple leaf guard](https://github.com/eliottcassidy2000/math/blob/df1ce84961d2e01b9056bb59086d180a323cc1d3/research/square_sum_subdivided_star_free_center_sharp_constant_one_20261214.md) with the [physical-window single/pair sieve for center 2](https://github.com/eliottcassidy2000/math/blob/15533ad139e1c8efeb0f210af6d5aeac7586221c/research/square_sum_center_two_quantitative_sharp_star_20261214.md). The two sieves run on different carriers and at different prime cutoffs. This is an induced-star construction, not a general forest or Hamiltonicity result.

## Moving center: count the conflicts before fixing C

Let M→∞ and write Z₀=log log M, ε=Z₀^(−1/3), δ=ε²/4. Use roots εM≤t≤M, with ports t²−C. Choose y=floor(log M/Z₀), and impose one nonsquare class for 2C modulo every odd prime ≤y. The combined modulus B is M^o(1), by Chebyshev, and there are δM²/B+O(1) suitable centers 1≤C≤δM². The local conflict equation a²+b²−z²=2C has p(p−1) solutions mod p: for each a, the nonzero value 2C−a² factors as (b−z)(b+z) in p−1 ways. Thus all such triples in [1,M]²×[1,2M] number at most
```
(M/B+1)²(2M/B+1) B² Π_(3≤p≤y)(1−1/p).
```
A triple belongs to at most one center. The mean number of conflicts per center is O(M/(δ log y)) by Mertens, hence a center C exists with O(M Z₀^(−1/3)) conflicts. Delete one endpoint per distinct conflicting pair. Also choose an odd prime 4/ε<P<8/ε by Bertrand, and discard the multiples of P. This costs O(εM); P≤y so 2C is nonsquare mod P. The root range guarantees positive ports.

## Moving leaf gap: count in the actual root window

Choose z=floor(Z₀), Q=exp(log M/(200 Z₀)), and R=ceil(8PQ/ε); P<z eventually. Put W=2 times the product of odd primes ≤z. For each class of t mod W with P∤t, choose one reduced gap-prime class mod W avoiding 2t+Pq≡0 at every p≤z. At P this follows from P∤t, at 2 use odd q, and at each other odd p only one reduced q class can be forbidden. The number n of candidate primes q in [Q,2Q] in that class is asymptotic to Q/(φ(W) log Q), uniformly, by the same Siegel–Walfisz estimate as the center-two proof: W≤(log M)^O(1) and is a fixed power of log Q.

For primes z<p≤R the forbidden class in t is determined by 2t+Pq. Two gaps have the same forbidden class exactly when p|q−q′, since p>P. Thus the one- and two-gap densities and their CRT second-moment bound are unchanged from the center-two proof. Here is the uniform size check for applying its physical-window truncation: log R=log Q+O(log Z₀); at depth 20Z₀+O(1), all squarefree moduli of the truncated inclusion-exclusion are ≤M^(1/4) eventually. One or two gaps impose at most two forbidden residues per prime. The sum of local rejection densities is ≤3Z₀ eventually. The difference of adjacent Bonferroni truncations in the model is O((log M)^(−15)); the physical counting error, divided by the size of a W-class, is O(W M^(−3/4) log M), by summing 2^ω(d)≤τ(d). Both are o(E²/z), where E=Π_(z<p≤R)(1−1/p)≫1/log R.

For completeness the normalized pair excess is O(1/z): expand the same-residue factors by squarefree d|q−q′, primes >z, with weights at most 1/φ(d) (indeed the relative CRT excess factor at p is 1+1/(p−1)). For d≤√Q, the other prime q′ has a reduced residue mod Wd, and Brun–Titchmarsh bounds its frequency by O(1/φ(d)); sum the resulting φ(d)⁻² over d>1 with all primes >z. For d>√Q, the divisor and totient bounds give Q^(−1/4) per distinct pair. The diagonal costs 1/(nE)=o(1/z). The normalized physical variance is therefore O(1/z). Chebyshev loses only O(M/z) roots across all W-classes. The estimate is applied to the whole physical interval before intersecting with the surviving independent port bank, so it requires no uniformity of the surviving roots.

## Incidence and height

At each retained root t choose a passing gap h=Pq and put leaf label C+h(2t+h). If a port for v meets this leaf, its positive root gap g satisfies g(2v+g)=h(2t+h). Since v≥εM and h≤2PQ=o(M), we have g≤2h/ε≤R. Roughness of 2t+h implies g|h. If g<h, then h/g≥min(P,q)>4/ε and
```
v=(h/g)t+(h²−g²)/(2g) > M,
```
impossible. Therefore g=h and v=t. Every leaf is C mod P and 2C is nonsquare mod P; hence leaf–center and leaf–leaf edges are absent. A leaf cannot equal a port or the center: in the first case t²≡2C mod P (impossible); in the second the added term is positive. No two leaves coincide because their unique ports differ. The center also cannot equal a port by the same nonsquare test. The largest leaf is ≤δM²+O(PQM+P²Q²)<M², and the ports all have labels ≤M².

Altogether the retained bank has M−O(M Z₀^(−1/3)) arms and maximum label ≤M². Taking M=r+O(r/(log log r)^(1/3)), with sufficient positive correction, and deleting surplus arms proves the upper bound. The lower bound follows from the number of distinct possible center-port square roots, at most √H+1. The exponent 1/3 in the stated upper error balances the omitted bottom εM against the port-conflict allowance M/(ε² log y); it is not a lower bound on the achievable error.

## Atlas crossing

The [divisor fiber card](https://github.com/eliottcassidy2000/abstract-structures/blob/32b5b4ccd9cb88f9f14e892c93902201070d0845/abstract-concepts/divisor-fiber-counts-versus-selected-reads.md) distinguishes the availability budget from the actual read. Here the center sieve uses many primes to pay for **port independence**, while the gap sieve needs only one marked prime witness per surviving port to enforce **leaf privacy**. The latter uses only one- and two-mark tests, just as in the [restricted Pell union transfer](https://github.com/eliottcassidy2000/math/blob/23094093456e10d17828b16bc943ffe6e012990b/research/erdos_straus_growing_pell_menu_fixed_progression_20261214.md), though the carrier and the resulting asymptotic are different.
