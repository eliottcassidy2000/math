# Binary popcount gives the weak-signal price of the next omitted read

[Euler's strict ordering](https://github.com/eliottcassidy2000/math/blob/3545c876b61610664ca23e0c20fbe250be7c45d1/research/euler-gilbreath-omission-strict-order.md) says every next fixed omission lowers the Gaussian testing curve. Its decrement has an exact weak-signal exponent and constant, including across a dyadic chart change.

Fix j≥1 and take any dyadic Q≥j+1. In the iterated Gaussian omission experiment let T_j(λ) be the testing TV with j omitted reads, always retaining the same independent paired likelihood. Let d=2^popcount(j) and let N_d be the count of shortest masks in the **lost dual coset**, equivalently length-Q binary polynomials of exact order j at x=1 and weight d. Then as λ↓0,
```
T_j(λ)−T_(j+1)(λ) ∼ N_d (2/Q)^d λ^(d−1/2)/(2 sqrt(2π)).
```
In particular individual steps on the same large-j leading plateau can first become visible at different powers of λ. This is a weak-signal limit with j fixed after the original row-length limit, not a uniform asymptotic as j grows.

## Counting the lost minimum words

On a common chart the duals are the ideals of (1+x)^j and (1+x)^(j+1) among polynomials of degree below Q (the corresponding Pascal bases are their descending powers). Their difference has exact order j. Write Q=2H and a word A(x)+x^H B(x) with deg A,deg B<H. In characteristic two it equals (A+B)+(1+x)^H B. If j≥H then A=B and the shortened polynomial B has exact order j−H; repeat its mask to get the original word. If j<H then A+B has exact order j. The least weight is obtained by choosing an optimal A+B and independently assigning each of its ones to A or B, with no overlapping ones. Consequently the minimum and count satisfy
```
d(Q,j)=2d(H,j−H),   N(Q,j)=N(H,j−H)     if j≥H,
d(Q,j)=d(H,j),      N(Q,j)=2^d(H,j) N(H,j) if j<H,
d(1,0)=N(1,0)=1.
```
This proves the popcount rule and evaluates the constant by one descent down the binary digits. Doubling Q for fixed j multiplies N by 2^d, exactly cancelling the change to (2/Q)^d.

## From the lost masks to TV

With lane variance v=2λ/Q, let L_j and L_(j+1) be the two extra likelihoods. Euler's projection gives L_(j+1) as a conditional expectation of L_j. Their orthogonal mask expansion gives exactly
```
E(L_j−L_(j+1))² = (cosh v)^Q Σ_(lost masks) (tanh v)^weight
                ∼ N_d (2λ/Q)^d.
```
Retain the independent paired likelihood A, lognormal with information λ, and put f_λ(b)=E|bA−1|/2. The conditional first-order term vanishes when expanding f_λ at L_(j+1). Its second derivative on b>0 is p_A(1/b)/b³. As λ→0, both L_j and L_(j+1) equal 1+O_P(λ), because the constant sign flip already lies in both groups (j≥1) and cancels every degree-one term. Uniformly along the random segment joining them, f_λ''(b)/f_λ''(1) therefore converges in probability to 1: the deviation of log b is o_P(sqrt(λ)). This normalized second derivative is globally bounded as λ↓0, by completing the square in the lognormal exponent. Finally the squared likelihood difference divided by λ^d is uniformly integrable. At fixed Q its leading product-sinh terms, after scaling by λ^(−d/2), converge in L⁴ to a finite multilinear Gaussian polynomial, all higher weights vanishing by Gaussian exponential moments. Averaging the Taylor remainder now gives f_λ''(1) E(L_j−L_(j+1))²/2 to leading order, and f_λ''(1)~1/sqrt(2πλ).

This complements the [large-offset nondyadic correction](https://github.com/eliottcassidy2000/math/blob/6676796e5840423d3d4102dfba85a987614a77e4/research/gilbreath-nondyadic-testing-correction-constant.md): here the first masks *lost by one read* are counted, not all masks remaining relative to independent folding. The binary descent echoes [Collatz's named budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), the minimum-weight versus count distinction echoes the [Camion–Busch gap ledger](https://github.com/eliottcassidy2000/math/blob/af093952a4685dd06362b8536a220ceb92c7cc20/05-knowledge/results/camion_busch_gaps_polyhedra_collatz_20261002.md), and conditional projection with a surviving named term echoes [the shared lattice mark](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd). No step estimates actual primes.
