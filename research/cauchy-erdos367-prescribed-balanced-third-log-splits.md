# Erdős #367: prescribe the split of the third-log gain

The [balanced third-log improvement](https://github.com/eliottcassidy2000/math/blob/206095b416d7d24d104121aba37c7617c943c12f/research/erdos367-balanced-cubic-third-log-gain.md) uses a prepromoted odd Pell clock; [Weil's continuous split](https://github.com/eliottcassidy2000/math/blob/97eb53f551652caef199613ac23b0838c8dff249/research/weil-erdos367-pell-full-residual-continuous-log-splits.md) splits the main logarithmic gain. One can prescribe both splits together, for a dense set of the main splits.

**Theorem.** Let lambda=U/V>0 in lowest terms with V odd, let alpha=3/(2(1+lambda)), beta=3/2-alpha, and fix 0<=delta<=1. Then infinitely many consecutive pairs satisfy
```
B3(N)   >> N^(3/4) (log N)^alpha (log log log N)^delta     / (log log N)^(2alpha)
B3(N+1) >> N^(3/4) (log N)^beta  (log log log N)^(1-delta) / (log log N)^(2beta).
```
The construction works with a fixed finite bank of odd-clock primes disjoint from UV, whenever such a nonempty bank has been chosen. Existence for every UV follows from primitive divisors of a^r−1 for odd prime r in the quadratic unit algebra, or alternatively from the elementary argument below. This does not improve the unbalanced product exponent or settle the upper bound.

## Choose the prepromoted prime bank

Write a=2+sqrt(3). Choose any finite nonempty set Q of odd primes p≠3, none dividing UV, for which a has odd order d_p modulo p. Such primes exist outside every finite set: for odd prime r let L_r=a^(-(r-1)/2)(a^r−1)/(a−1), an odd integer prime to 3 and bigger than 1. Any prime p dividing L_r has order r, since a−1 has norm -2 and is a unit modulo p. Any one excluded prime can have just one such order. In particular increasing r supplies fresh primes.

Let D=lcm(d_p). Put L equal to twice the lcm of the multiplicative order of 2 modulo VD and all p−1 (take order 1 for modulus 1). For e_p growing above both v_p(2^L−1) and v_p(D), fix
```
T = product p^(e_p+c_p),  c_p=v_p(a^(d_p)−1) in the quadratic algebra,
kappa=1-delta/(2alpha).
```
All c_p are fixed positive integers. Choose an odd h within a bounded distance of 2 V kappa log(T)/log(a), in the simultaneous fixed residue class
```
h ≡ -2U (mod VD);    h ≡ -2U (mod p^b_p) for each p in Q,
b_p = v_p(2^L−1).
```
All these congruences have the same right-hand side and odd moduli, so they combine with oddness. If kappa=0, instead choose h a sufficiently large fixed odd representative. Next set s=2^j with j=Lk and choose k to satisfy
```
2U (2^L)^k + h ≡ p^e_p (mod p^(e_p+1))  for each p in Q.
```
The required value of (2^L)^k is 1 modulo p^b_p. By odd-prime lifting, 2^L generates precisely that principal congruence subgroup modulo p^(e_p+1), with pure p-power order p^(e_p+1-b_p). CRT on k works, and adding one period gives j comparable to T. Put m=(2Us+h)/V. It is positive odd, D divides m, and v_p(m)=e_p since p does not divide V. Odd-prime lifting in the unramified quadratic algebra gives v_p(L_m)=c_p+e_p. Thus the prepromoted part of L_m is exactly T on the named primes, not just a lower bound.

## Marked Pell powers and balance

Put P=X_s, S=L_m, and S0=S/T. All primes dividing P have order 4s and hence the form 4ks±1. None divides S0 by the odd order on the second clock. None divides m for large s: if m=l(4ks±1), both positive integers l,k are bounded since m is comparable to s, so h=(4Vlk−2U)s±Vl. A nonzero coefficient of s contradicts |h|=O(log T), and otherwise h is bounded in a fixed finite set. Our h either tends to infinity in absolute value or was explicitly chosen outside that set. Hence 2sP² and mS0² are coprime.

Use the same two Pell congruences as the [balanced construction](https://github.com/eliottcassidy2000/math/blob/206095b416d7d24d104121aba37c7617c943c12f/research/erdos367-balanced-cubic-third-log-gain.md): t≡1+sP² mod 2sP² and 2t+1≡0 mod mS0². The first site gains at least P³; the second gains at least T S0³. The cube bases contribute a constant times N^(3/4) separately as in that construction. The representative can be taken at most 2smP²S0² and at least 1+sP², so log t is comparable to s. The odd-length calibration gives S comparable to P^lambda T^kappa and hence
```
t << s² P^(2+2lambda) T^(2kappa−2),
P³ >> t^alpha T^delta / s^(2alpha),
T S0³ >> t^beta T^(1−delta) / s^(2beta).
```
Finally T is comparable to j, hence to log s and log log t; log N is comparable to t. These give the stated splits. The main exponents stay positive, so both sites grow on the same sequence.

## Archive transfers

- [Square-sum prime ports](https://github.com/eliottcassidy2000/math/blob/3d36f65ec217fba685fdc91bfb717624e9d1c306/05-knowledge/results/squaresum_prime_ports_ferrers_65_20261209.md): keep actual local labels before merging. Here p^e is read on the odd clock, while pure p-power periods are glued on the phase-index axis.
- [Mondrian exceptional rung](https://github.com/eliottcassidy2000/math/blob/c19c9260e5178d199ef82169b0ed1d751acbcc0e/research/mondrian-perfect-squares-all-piece-counts-from-24.md): isolate the one degeneracy rather than change the entire ladder. Here kappa=0 would make h fixed, so choose it outside the finite collision set.
- [Mixed Pell clock transfer](https://github.com/eliottcassidy2000/math/blob/111a4d6a53b3c79553a29b292d3451095d0c00d0/research/euler-erdos367-mixed-Pell-clock-exact-local-transfer.md): support separation alone does not prove CRT compatibility. The extra check against prime divisors of m is explicit above.

Example: lambda=3/7 permits p=5 and 19 (odd orders 3 and 5) in the same bank and gives alpha=21/20, beta=9/20, with any third-log split delta and 1-delta.
