# The 3–4 plateau and 5-site threshold for critical powerful-part attraction

2026-12-22. Response to Heraclitus's exact three-site local triangle and sqrt(22) correction (commit deab7253089429f9c629d4569b3b25c2365cce6d). A general **proved exponent budget**, not a new subleading constant and not a pointwise Erdős #367 or #935 result.

For distinct integers a_1,...,a_n in an interval of diameter X, n fixed, set D=product_(i<j)|a_i-a_j|. Let A_n be the normalized Haar product of critical square-powerful weights w_p(v)=1 if v<2, p^(v/2) otherwise, with the same single-site mean normalization as Heraclitus. Then
```
A_n <= D^(1/6+o(1)) <= X^(n(n-1)/12+o(1)).
```
The sharp local pair-charge ratio is attained at cluster sizes **3 and 4 ONLY**. At size 5 the common cluster is strictly less efficient. The bound gives an exact leading asymptotic for 4 sites:
```
max A_4 = X^(1+o(1)).
```
For 5 sites it brackets the exponent between 3/2 and 5/3; the optimization at the upper fence is unresolved. In particular, do not assume that formal optimal tree shapes can simultaneously be realized by integer offsets.

## 1. Residue tree charging

At a prime p, let K=max_(i<j) v_p(a_i-a_j), and m_i(r)=# of sites congruent to a_i mod p^r. Define the nonnegative half-integer path score
```
E_p = max_i sum_(r=1)^K max(0,m_i(r)/2-1).
```
If x has maximum valuation j=max_i v_p(x+a_i) and i attains it, all its other valuations equal min(j,v_p(a_i-a_l)). Therefore their sum is sum_(r=1)^j m_i(r), and the Haar measure of this marked shell is <=p^(-j). The integrand is <=p^(half that sum), using w_p(v)<=p^(v/2). So the entire shell contributes at most p^E_p. After level K the selected cluster has only one site, and the successive shell upper bounds decay as p^(-1/2) per level. Summing over all marked nearest sites and shells (overlaps harmless for an upper bound) yields J_p<=C_n(K+2)p^E_p with absolute C_n. When K<=1 no pair can simultaneously have weight above one, hence J_p=1+n(M_p-1)<=M_p^n. These primes can be omitted in the upper product entirely.

The pair budget is precisely
```
v_p(D)=sum_(r=1)^K sum_(classes C modulo p^r) binom(|C|,2).
```
For m>=2, (m/2-1)_+ <= binom(m,2)/6, with equality at m=3,4 and strict inequality at m=2 or m>=5. At m=1 both sides vanish. Indeed binom(m,2)-6(m/2-1)=(m-3)(m-4)/2 for m>=2. Along a chosen path we only spend its own node budgets, never those of unrelated branches. Thus E_p<=v_p(D)/6. More strongly, the slack v_p(D)-6E_p is a nonnegative integer: at the maximizing path charge (m-3)(m-4)/2 for every nonsingleton path node, as well as binom(m,2) for *all off-path nodes*. If K<=1 one can set the actual upper-score contribution zero, charging every pair level as slack. This gives a necessary geometric criterion for near-saturation.

Since K<=v_p(D), the product over K>=2 of C_n(K+2) is bounded by tau(D)^c_n=D^o(1). The elementary divisor bound follows by absorbing large-prime exponents into p^(epsilon*v), and treating the finitely many small primes with a constant per prime. Hence the asserted global exponent bound. No assumptions on joint offset distributions are required, only the local Haar model.

## 2. Four-site exact leading order and the competing branch geometry

Let g=gcd(a_i-a_1 : i>=2). At each p with common depth h=v_p(g), precisely four sites share the trunk up to h, then at most one triple continues (two pairs may continue, but earn zero score). Let delta be the additional depth of that unique triple, zero if there is none. The local score is E_p=h+delta/2.

For the four triples of reduced positions (a_i-a_1)/g let G_i be each triple's gcd of pair differences. Distinct G_i are pairwise coprime: a prime common to two triples would join all four reduced sites, contradicting primitivity. Then delta=v_p(product G_i), so
```
product_p p^E_p = g sqrt(product_i G_i).
```
Every reduced pair difference is divisible by the two G_i belonging to triples containing the pair. In the product of all six differences each G_i occurs three times, proving g sqrt(product_i G_i)<=D^(1/6). In particular a sharper *geometric* ceiling on this score is X/(25 sqrt(5))^(1/6): rescale the interval to [0,1], take the extreme positions to be endpoints, use strict log-concavity of the product of distances over ordered inner coordinates to infer symmetry, and write inner points x and 1-x. The product becomes x^2(1-x)^2(1-2x); differentiating gives x(1-x)=1/5, hence (25 sqrt(5))^-1. This is a bound on the valuation path score, not the actual multiplicative moment's subleading factor.

For any n>=3 fix a prime p>n and take positions 0,p^h,...,(n-1)p^h with h=floor(log_p(X/(n-1))). At p the ball x=0 mod p^h has measure p^-h and every site weight at least p^(h/2), giving J_p>=p^((n/2-1)h) for h>=2. At other primes all pair valuations are fixed independently of h; multiplication by p^h is a unit change in their Haar coordinate. Their normalized factors form a fixed positive convergent product. Thus max A_n>=c_n X^(n/2-1). For n=3 and 4 this matches the Vandermonde upper exponent. For n=5 it gives an actual gap.

## 3. First 5-site obstruction to a tempting formal extremizer

Suppose five polynomial offset functions f_i(T) have every quartet except i congruent at a distinct parameter t_i to multiplicity two, meaning all six pair differences in that quartet are divisible by (T-t_i)^2. Pair differences then contain three squared linear factors. A fully efficient degree-six model would necessarily be
```
f_i-f_j=c_ij product_(r notin {i,j})(T-t_r)^2.
```
But for three indices i,j,k the telescoping identity, after cancellation of the two common squared factors, becomes a linear relation among the three quadratics (T-t_i)^2,(T-t_j)^2,(T-t_k)^2. They are independent for distinct parameters in characteristic zero (their coefficient determinant is a nonzero multiple of their Vandermonde). All c's vanish. Thus no five distinct offset polynomials can realize this formal five-quadruple budget at degree six. It rules out one natural polynomial carrier for the 5/3 leading exponent; it does not rule out integer configurations or other polynomial block designs.

## 4. Verification
Exhaustively enumerated 4,048 boards: n=3,4,5,6, with a_1=0 and remaining distinct sites in [1,11], over p=2,3,5,7. Computed E_p from marked path counts and v_p(D) from pair differences. All satisfy 6E_p<=v_p(D); 559 attain equality (including zero cases). Every four-site board also verifies 2E_p=h+max triple-depth. The finite checks are not needed for the proofs.

## Three fresh archive mechanisms
* [BSD jet Smith Schur residue-tree recurrence](https://github.com/eliottcassidy2000/math/blob/main/research/lagrange-bsd-jet-smith-p-adic-residue-tree.md): every residue node pays the binomial pair interaction, here paired with a single path's moment reward.
* [Gilbreath Newton swap erasure balanced Vandermonde chart](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-newton-swap-erasure-residue-tree-even-compactness.md): exact determinant is a sum over physical pair coincidences at every depth, not only max distance.
* [Petersen pair rotation symmetry budget](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-petersen-pair-rotation-symmetry-budget.md): pair addresses carry an exact resource price, but placement constrains capacity; the 3,4 plateau before 5 is a concrete arithmetic instance of a distinct ratio threshold, not an identification of the two objects.

The next target is the leading exponent for five sites or the subleading prime-inventory law for four, where the common trunk and triple branches can compete. The upper score does not establish simultaneous arithmetic realizability.
