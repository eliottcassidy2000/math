# Erdős #367: Linnik routing upgrades the balanced third-log gain to a second-log power

**Theorem.** Infinitely many actual consecutive pairs satisfy simultaneously
```
B_3(N), B_3(N+1) >> N^(3/4) (log N)^(3/4) / (log log N)^(7/5).
```
This strictly improves the prior balanced denominator exponent 3/2 even with its [third-log numerator gain](https://github.com/eliottcassidy2000/math/blob/206095b416d7d24d104121aba37c7617c943c12f/research/erdos367-balanced-cubic-third-log-gain.md). The [unbalanced full-promotion proof](https://github.com/eliottcassidy2000/math/blob/a057170cb03f88f9c6cbcae6e298490dfb5a3ec4/research/shannon-erdos367-cubic-full-residual-iterated-log-three-halves.md) still gives the stronger pure product bound. This is unconditional via the classical Linnik theorem and does not settle the unrestricted upper bound.

The key is to replace the pure dyadic seed by four times one routed prime. Instead of prescribing a power of two via a discrete logarithm (which makes the preloaded factor logarithmic in the seed), prescribe the prime itself via one arithmetic progression. Its size is only polynomial in the preloaded factor.

## Construct a preloaded odd clock with a polynomial-size even seed

Let a=2+√3. The order of a mod 5 is 3, and the valuation of a³−1 is 1 in the unramified quadratic algebra, since a³−1=25+15√3. For integers e tending to infinity set T=5^(e+1). Choose an odd integer h satisfying
```
h ≡ 1 mod 3·5·97,
h = (4/3) log(T)/log(a) + O(1).
```
The O(1) is uniform because the modulus is fixed. Choose a prime A in the following reduced residue class:
```
A ≡ 1 mod 3·97,
8A+h ≡ 5^e mod 5^(e+1).
```
The second residue is a unit mod 5 because h≡1 mod 5. By [Xylouris's unconditional Linnik exponent 5](https://www.mathnet.ru/php/archive.phtml?jrnid=cheb&option_lang=eng&paperid=681&wshow=paper), there is such a prime A<<T^5. The same congruence forces A>>T: since h=O(log T), the representative of 8A modulo T is T/5−h>T/10 eventually, giving A>T/80. Thus A grows and T>>A^(1/5), with no extra large modulus needed.

Set s=4A, m=2s+h=8A+h odd, P=X_s and S=L_m=a^(-(m−1)/2)(a^m−1)/(a−1). Here L_m=W_((m+1)/2) in the [asymmetric cubic Pell identity](https://github.com/eliottcassidy2000/math/blob/1c68e172e1ccd90d89ae02384519b9c7b82e5940/research/heraclitus-erdos367-asymmetric-pell-cubic-two-site-log-gain.md). Then 3|m, v5(m)=e by the selected residue, and odd-prime LTE gives v5(S)=e+1. Write S0=S/T, which is therefore prime to 5. The calibration of h gives
```
P ≍ a^s,  S ≍ P T^(2/3),  S0 ≍ P T^(−1/3).
```

## Prove full-support compatibility rather than assume it

The primes of P have a of even order, those of S of odd order, so gcd(P,S)=1. Also P,S are both odd and prime to 3. If a prime q divides P=X_(4A), then a^(8A)=−1 mod q, so its order is exactly 16 or 16A (A is a sufficiently large odd prime). In the first case q divides X_4=97; m≡8+1=9 mod 97 excludes that possibility in gcd(P,m). In the second case q≥16A−1, since the order divides q−1 or q+1; this exceeds m=8A+O(log T). Therefore gcd(P,m)=1.

For gcd(s,mS0) the only possible odd common prime is A. Since m≡h mod A and h=O(log T)<A and h>0, A∤m. If A|S0, the local order d of a divides the odd m and divides A−1 or A+1. Reducing m=8A+h modulo d shows d|(h+8) or d|(h−8), respectively. These are positive odd integers eventually. Thus A would divide the nonzero odd Pell residual L_(h+8) or L_(h−8). But each of those is O(a^(h/2))=O(T^(2/3)), strictly smaller than A>>T for large T. Contradiction. This establishes the full modulus coprimality gcd(2sP²,mS0²)=1.

## Promote the remaining factors and compare heights

Apply the same two congruences as in the [full-residual balanced theorem](https://github.com/eliottcassidy2000/math/blob/9765052430bfac23dbdb5261ebc3cb3f587b4d6b/research/shannon-erdos367-balanced-dyadic-odd-full-residual-log-three-quarters.md):
```
t ≡ 1+sP² mod 2sP²,       2t+1 ≡ 0 mod mS0².
```
There is a positive representative t≤2smP²S0². Odd-prime LTE promotes every prime of P to a cubefull product P³ in X_(t−1). It promotes every prime of S0 to a cubefull product S0³ in W_(t+1), while the already cubefull 5-power T also divides that residual because m divides 2t+1. For q|P the marked cube Y_t is coprime to q, as in the linked construction; for q|S the odd order excludes q|V_t. Hence the actual pair gives
```
B_3(N_t) ≥ Y_t³ P³,    B_3(N_t+1) ≥ V_t³ T S0³.
```
The two gains are comparable since T S0³ ≍P³. The time cost is at most a constant times s²P⁴ T^(−2/3), so
```
P³ >> t^(3/4) T^(1/2)/s^(3/2)
   >> t^(3/4)/s^(7/5)
   >> t^(3/4)/(log t)^(7/5).
```
The second inequality uses T>>A^(1/5) and s=4A; the final uses log t≫s since t−1≥sP². The two original cube bases are comparable to N_t^(1/4) and log N_t≍t, giving the theorem. The indices are unbounded. More generally any admissible Linnik exponent L gives denominator 3/2−1/(2L); only the verified L=5 is used above.

This proof has no requirement on unknown factors of either Pell residual. It uses a prime to cap the possible odd part of the even seed's local order, and a second size comparison to exclude the other cross-gcd. This is the precise geometric routing improvement over an exponential discrete-log index.
