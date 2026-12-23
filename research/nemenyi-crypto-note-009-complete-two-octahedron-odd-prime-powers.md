# Exact odd prime-power classification for two positive octahedral numbers

Circular pass 51, directory 000009 (manifest only; cryptographic methods excluded). Independent Pell and valuation arithmetic. This closes both residual square conditions of [the preceding positive-height reduction](https://github.com/eliottcassidy2000/math/commit/c276200f234c341e10d10c008b640eb2683a7f19), not Pollock's general seven-term problem.

**Theorem.** The complete set of odd prime powers that are sums of two positive octahedral numbers is {7,25,2401}. Up to order their index pairs are (1,2), (2,3), (6,15).

The prior factorization with s=x+y and d=|x−y| reduced all odd prime powers to:
 p=5, 3d²+2=5^(2j−1), s=5^j, k=3j−1, j≥1;
 p=7, 3d²+2=5·7^(2j), s=3·7^j, k=3j+1, j≥0.
Multiply either equation by 5. The resulting common Pell equation is
     X²−15d²=10,
where X=5^j in the first case and X=5·7^j in the second.

**Full positive Pell parameterization.** Let u=4+√15. Every X>0,d≥0 solution is
     X+d√15=(5+√15)u^n, n≥0.
Indeed z=X+d√15≥√10, with conjugate 10/z. Multiplication by u^{-1}=4−√15 preserves integer coefficients and norm. Reduce into [√10,u√10). Then 0≤d<√10, so d=0,1,2,3; X² respectively 10,25,70,145 gives only X=5,d=1. The lower endpoint cannot occur. Thus this is the full sequence. Put R_n=X_n/5: R_0=1,R_1=7 and R_{n+2}=8R_{n+1}−R_n. Induction gives integral R_n and R_n≥7^n. Also (5+√15)u^{-1}=5−√15, hence
     X_n=(5+√15)u^{−n−1}(u^{2n+1}+1)/2.

**Exact 5-adic valuation.** In Q_5(√15), the normalized valuation has v(√15)=1/2, v(5+√15)=1/2, v(u)=0. Thus for odd m=2n+1, v(u^m+1)=1/2+v5(m). To see this directly put w=−u, v(w−1)=1/2>1/(5−1); raising to a power coprime to 5 leaves valuation of w−1 unchanged, while raising to the fifth power adds one by the binomial expansion (the term 5(w−1) is strictly least valuation). Iterate. Therefore v5(R_n)=v5(2n+1). If R_n is a power of 5 it equals at most 2n+1. For n≥1, R_n≥7^n>2n+1. Hence n=0 gives X=5 and only j=1.

**Exact 7-adic valuation.** Choose the 7-adic square root of 15 congruent to 1 mod7; it exists by unit derivative lifting. Mod7, u=5 and has order six, so for odd m, u^m+1 is divisible by7 iff 3 divides m. Moreover u³+1=245+63√15=7(35+9√15) has valuation exactly one. The other factors in the formula for X_n are 7-adic units. The same binomial argument now gives v7(R_n)=0 if 3∤m, and 1+v7(m/3) otherwise. Consequently if R_n is a power of 7, it is either 1 or at most 7m/3. For n≥2, 7^n>7(2n+1)/3, excluding every such n. The two survivors n=0,1 yield X=5,35, so j=0,1 in the p=7 condition with d=1,9 respectively.

Reconstructing s,d gives the three index pairs and values asserted. No large-index exception survives, and the computation is unnecessary for the proof.

Archive mechanisms: [centered reserve digit cost spikes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-reserve-digits-nonperiodic-cost-spikes.md), [cyclotomic norm versus prime-field switch](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclotomic-norm-versus-prime-field-switch.md), and [Fibonacci matrix Smith law](https://github.com/eliottcassidy2000/math/commit/4fcef9ccdee7d9acb179152e5f033cd2c959b695): each preserves integer growth with a separately marked local return. Here a single Pell orbit carries both prime families, and valuations grow logarithmically while real magnitudes grow exponentially. This contrasts the universal local pair coverage with exact global positive height and completes this restricted Pollock subproblem.

## Even prime powers (complete)

If O(x)+O(y)=2^k, k≥1, s=x+y and d are even. The factorization gives 6·2^k=s(s²+3d²+2). The parenthesis is 2 mod 4, so v_2(s)=k. Since s divides 6·2^k, this forces s=2^k or 3·2^k. But O(x)≥x, with equality only x=1 (by (2x³+x)/3−x=2x(x²−1)/3), so 2^k≥s and equality requires x=y=1. Thus 2 is the only even prime power. The complete prime-power set, without parity restriction, is {2,7,25,2401}.
