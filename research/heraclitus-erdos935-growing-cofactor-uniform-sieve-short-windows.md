# Erdős #935: short windows when the retained fraction decays

Fix k≥3, c>0 and 0<δ<1. Count starts n∈[X,X+H], 1≤H≤X, for which the powerful part of the k-term block product retains at least cX^(−δ) of the full product. Unconditionally the number is at most
```
O_(k,c,δ)(1 + min(H, X^((2+5δ)/7) + X^(3δ/5)(H/√X)^(4/5))).
```
At H=X this removes the log^(1/5) factor from the [previous decaying-fraction estimate](https://github.com/eliottcassidy2000/math/blob/fc7847303362e9d16a70fd3cdb4e94bd97719137/research/erdos-935-decaying-fraction-exception-count.md). In short windows the first term takes over at length X^((6+δ)/7). For δ=0 use the [fixed-fraction theorem](https://github.com/eliottcassidy2000/math/blob/a9346259db96062b1d420e160452064fcd1c3a2a/research/heraclitus-erdos935-short-window-logarithmic-crossover.md), which retains extra logarithmic savings. These are bounds on sparse exceptions, not the shared pointwise bound of #935(i) and #367.

## Uniform sieve in the growing cofactor bank

Write n+i=a_i b_i³ u_i² as in the previous estimate (a_i is the exactly-once factor). Its small-prime correction gives ∏ a_i≤Z=K_(k,c) X^δ. For b_0,b_1≤Y retain the first two labels. At any odd prime p∤a_0a_1 there are exactly p forbidden ordered residue pairs out of the p² pairs modulo p: the two axes give (p+1)/2 classes each and share the origin. The two quadratic-residue conditions are the ones in [Hardy's fixed-cofactor sieve](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-erdos935-pell-core-pair-sieve.md). Per fixed label pair at most one start lies in the enclosing dyadic band by the same Pell separation.

The crucial point is keeping Hardy's Selberg bound uniform in M=2a_0a_1. With z=Y^(1/10), let
```
G_M(z)=Σ_{d≤z,(d,M)=1} μ²(d)/φ(d).
```
Factor each squarefree d in G_1(z) as eu where e divides rad(M), (u,M)=1. Since G_M is increasing, this gives G_1(z)≤G_M(z)∏_{p|M}(1+1/(p−1)) = G_M(z)M/φ(M). Also G_1(z)≫log(2z), from the squarefree harmonic sum. Hardy's choice of sieve weights therefore counts b pairs by
```
O((M/φ(M))Y²/log(2Y) + z^4(Y+z²)).
```
The remainder bound is uniform: for each squarefree modulus q the p forbidden classes tensor to exactly q classes of ordered pairs modulo q, and |λ_d|≤d independently of the excluded primes. That remainder is dominated by the stated main upper bound for all large Y, and smaller Y follows by increasing the constant.

Write w(a)=a/φ(a), with w(1)=1. The divisor expansion w(a)=Σ_{d|a} μ²(d)/φ(d) gives Σ_{a≤U} w(a)≪U, since Σ μ²(d)/(dφ(d)) converges. Partial summation then gives Σ_{a≤Z} w(a)/a≪log(2Z). Since w(2ab)≤2w(a)w(b), summing over a_0 a_1≤Z yields the uniform small-core count
```
O(Z log(2Z) Y² / log(2Y)).
```
The (\log Z) cost of the growing cofactor bank has not vanished by assumption: it is canceled by the uniform label sieve.

## Large-core and crossover

If either selected b>Y, fix its a and enumerate u≤O(√(X/a)/Y^(3/2)) first. For such u the interval available for b has length O(H/(X^(2/3)a^(1/3)u^(2/3))). Summing length plus one, then Σ_{a≤Z} a^(−1/2)≪√Z, gives
```
O(√Z (H/(√X √Y) + √X/Y^(3/2))).
```
Choose Y=max{(X/Z)^(1/7), (H/√(XZ))^(2/5),1}. For δ fixed in (0,1), log(2Z)/log(2Y) is bounded in X and δ. Each large term is O(ZY²); expanding the two possibilities gives the announced bound. It applies to all starts in each window without any distributional assumption on the Pell orbits or conjecture on primes.
