# Composite first Type II rows in the full-prefix Erdős–Straus construction

Fix m≥4 and impose the [common full-prefix exclusion](https://github.com/eliottcassidy2000/math/blob/3b99c9b7b035eb3e504d85c860bd09127450eb78/research/erdos_straus_exact_logarithmic_first_type_ii_rows_20261214.md) p≡1 modulo m L, with L=lcm(mv−1:1≤v<Y). Set D=mY−1 and g=gcd(D,L).

**Exact terminal criterion for this fixed prefix class.** There exist infinitely many primes in the class whose first Type II row is exactly Y if and only if
```
there are coprime a,c≥1 with ac|Y and a+c≡0 mod g.
```
This extends the earlier construction with prime D to genuinely composite terminal moduli. For instance, for m=4 and D=3q with q>3 prime, it works exactly when Y=(3q+1)/4 has a prime divisor congruent to 2 mod 3. Thus q≡5 mod 8 gives an infinite composite family. There is also a restriction: for all sufficiently large successful Y (depending only on m), the unique fresh prime power in D relative to L has exponent one or two. These are results about a specific common CRT class and the scaled Type II row, not a proof of Erdős–Straus or a bound against all possible prefix classes.

## Shared-factor compatibility and the terminal fractions

Necessity is the primitive ratio condition from the cited full-prefix proof: a+pc≡0 mod D for coprime a,c with ac|Y. Since p≡1 mod g, this implies g|a+c. Conversely a choice obeying that condition gives the reduced terminal congruence p≡−a/c mod D, because both a and c divide Y and are units mod D. It agrees with the prefix congruence exactly on g. CRT and Dirichlet give infinitely many positive primes in the resulting reduced class.

To recover the fractions, put S=(a+pc)/D,
```
w=(Y/a)S,       x=(Y/c)S.
```
These are positive integers. For sufficiently large p one has w≥Y, and p∤x follows from D S≡a mod p. The identity D S=a+pc gives
```
m/p = 1/x + 1/(pY) + 1/(p w).
```
The cited prefix exclusion rules out every earlier row even when its modulus is composite. For m=4,Y=4,D=15, L=231 and g=3; a=1,c=2 give the actual prime 3697 and the denominators 986,14788,7290484. The competing row Y=13,D=3·17 fails the compatibility test: all factors of 13 are 1 mod 3.

For any fixed s with 2≤s<m and gcd(s,m)=1, take an arbitrarily large prime q in the reduced class s q≡−1 mod m(s−1), and set D=sq. Its first multiple in the progression −1 mod m is exactly sq, since s is the least positive multiplier, so q is not in L. The fixed cofactor s divides L for large q, so g=s. Also s−1 divides Y, hence a=1,c=s−1 works. The earlier least-prime argument still gives a terminal p with log p=Θ_m(Y): the progression has modulus at most mLD, and no prime in the prefix class below mL+1 can occur. For m=4,s=3 specifically, 3∤Y, and a+c≡0 mod3 requires that one of a,c, hence Y, have a prime factor 2 mod3. A single such prime as c works conversely. This gives the exact assertion, not merely the even-Y family.

## Why a growing fresh cube cannot open the terminal row

If no prime power of D is fresh, g=D and a+c≤Y+1<D rules out success. If q^e||D is fresh, the smallest positive multiplier t with t q^e≡−1 mod m is at most m and must satisfy t q^e=D: otherwise the smaller multiple would be in the prefix. In particular q^e≥D/m. For D>m² two powers of different primes cannot both be fresh, since their product would exceed D. Write D=s q^e with s≤m. For q>m, q^{e−1} already divides L if e≥2, because a multiplier at most m gives a smaller row. Thus success implies q^{e−1}|a+c.

Let A=max(a,c), B=min(a,c), and put u=Y/A. Then B|u, A≥q^{e−1}/2, and u≤2q for q>m. Multiplying the congruence q^{e−1}|A+B by mu gives
```
q^{e−1} | m u B + 1.
```
Since u,B≤2q, exponent e≥4 is impossible once q is sufficiently large in terms of m. If e=3, write u=rB and m r B²+1=j q² with bounded positive j. The inequality u≤2q implies B≫_m q and hence bounded r. We also have B|Y, so s q³≡−1 mod B and j q²≡1 mod B. Therefore B|(s q+j); write s q+j=k B with bounded k. Substitution gives
```
m r(s q+j)² + k² = j k² q².
```
There are finitely many choices of s,r,j,k in terms of m. For each, this is a nonzero polynomial in q (its constant term is positive), so only finitely many such primes occur. Finally if q≤m, choose fixed j₀ with q^{j₀}>m. The power q^{e−j₀} occurs earlier whenever e>j₀, so the same A,B,u argument bounds u in terms of m,q and forces q^{e−j₀}|(muB+1). Hence e is bounded for the finitely many small q as well. This proves the exponent restriction for sufficiently large successful rows; it does not classify fresh squares.

## Exact small checks

For primes q<500 with q≡1 mod4, the m=4,s=3 test gave 32 compatible and 12 incompatible terminal rows in 44 cases. Exhausting all primitive pairs agrees with the prime-factor criterion. At the explicit prime 3697 the seven primitive pairs from rows 1–3 all fail, and the reciprocal identity at row 4 verifies by integer multiplication. For q=73, Y=55 demonstrates a compatible odd row by c=5; evenness of Y is not the exact criterion.

## Addendum: complete classification for m=4 in the +1 prefix class

For m=4, the terminal row Y can be prescribed in this common +1 prefix class **exactly** in the following two cases:
1. D=4Y−1 is prime.
2. D=3q with q>3 prime and Y has a prime divisor that is 2 mod 3.

In particular **no fresh prime square or higher prime power opens a terminal row** for the Erdős–Straus numerator 4 in this class. This is compatible with fresh-square lanes for other numerators, where the local constraints are different.

For D≤16 the only rows are D=3,7,11,15, covered explicitly. Above 16 at most one prime power is fresh, and if none is fresh then g=D blocks the row. Write a fresh power as q^e||D. Its least multiplier s must satisfy s q^e=D and is one of 1,3. For q>3 and e≥2 the earlier lcm contains q^{e−1}, since its first multiplier is at most 3; it also contains s. The overlap therefore requires s q^{e−1}|a+c. Put A=max(a,c), B=min(a,c) and u=Y/A as before. Then
```
u ≤ 2Y/(s q^{e−1}) = q/2 + 1/(2s q^{e−1}),
u ≤ (q−1)/2,     B≤u,     q^{e−1}|4uB+1.
```
If e≥3 the final positive quantity is at most (q−1)²+1<q², impossible. If e=2, necessarily s=3, and Y=(3q²+1)/4 is odd and not divisible by 3. For any prime ℓ|Y the residue −3 is the nonzero square (3q)² modulo ℓ, so ℓ≡1 mod3 (equivalently, x²+x+1 has a nontrivial root modulo ℓ). All a,c are then 1 mod3, contradicting the necessary shared factor 3 in a+c.

The remaining small prime q=3 with a fresh power has s=1 and odd exponent e. For e≥3 the earlier lcm contains 3, and Y=(3·(3^((e−1)/2))²+1)/4 has the same property that every prime factor is 1 mod3. Again a+c is not divisible by 3. Hence only exponent one survives, yielding the two displayed cases.

A direct check on the 1,228 primes 5≤q<10,000 found no compatible primitive pair at D=3q²; the norm argument establishes that exclusion for every q. The obstruction is local to the chosen prefix class. For example it does not say that an arbitrary prime p can never first hit at a row whose modulus is 3q².
