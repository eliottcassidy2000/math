# Change the base: primitive rigidity and a Golay factor tower from 1024

2026-12-12. Follows the [binary rigidity and elliptic five-cycle](https://github.com/eliottcassidy2000/math/blob/893ed740aa6737fbc69deaf3ebdc6349c043bc66/05-knowledge/results/littlewood_1024_power_family_tournament_cube_and_elliptic_89_clock_20261212.md). Consider positive integers X,Y,B,K with B≥2, gcd(B,K)=1, and
```
B^(3X+1) = (3X+1)^Y + K·B^X,    0<K<(B−1)B^(2X).
```
The upper cutoff puts the perfect power strictly between B^(3X) and B^(3X+1).

## Primitive bases, and the first nonprimitive base

If B is **not itself a perfect power**, the only solution is B=2, X=Y=K=3. To see this, put n=3X+1. For each prime p dividing B, taking valuations after subtraction gives Yv_p(n)=Xv_p(B). The prime exponents of a primitive B have gcd 1, so v=X/Y is a positive integer by Bézout, and n/B^v is coprime to B. Since n>B^(3v), necessarily n≥B^(3v)+B^v, and
```
B > n^Y/B^(3X) ≥ (1+B^(−2v))^Y > 1 + B^v/(3v).
```
The last step uses Y=(n−1)/(3v) and Bernoulli. Thus for B≥5, v≥2 is impossible: B^v/(3v)≥B²/6>B−1. At v=1 and B=5, Y≥43 and the first five binomial terms of (26/25)^43 already exceed 5. For B≥7 use log(1+1/B²)≥1/(B²+1). The logarithm of the lower bound is at least B/3−1/(3(B²+1)), which exceeds log B at B=7 (since exp(2)>7) and stays above it by differentiation. Bases divisible by 3 are immediately impossible, since they would force 3|(3X+1). Base 2 is the earlier binary theorem, including its full allowed K range.

At B=4 the unique solution in the same small-correction class is **X=3, Y=6, K=759**. With v=v₂(n), we have vY=2X and X odd. The analogous inequality is 2^v<9v/2; hence v≤4, and v=4 cannot divide 2X. If v=1, n≥10 and Y=2X. Every X≥5 gives n^Y≥16^(2X)>4^(3X+1), leaving X=3. If v=2, then n≥68 and Y=X≥23; convexity gives n<64·2^(2/Y)≤64+128/23, so only n=68 could have valuation two, but it is not 1 modulo 3. If v=3, then n≥520 and Y=2X/3≥116, so n<512+1024/116<521. The only candidate n=520 gives X=173, not divisible by 3. Substitution at X=3,Y=6 gives K=759.

## A literal lift, and where 11, 23, 31, 89 enter

The identity divided by 2³ is 128=125+3. Raising the original equality of two terms plus a defect to positive integer powers e gives the family
```
(2^e)^10 = 10^(3e) + (128^e−125^e)·(2^e)^3.
```
This is in the strict correction range at every e, since 125^e>64^e. The first lift is
```
4^10 = 10^6 + 759·4^3,       759 = 3(128+125) = 3·11·23.
```
The Golay numbers here are actual factors of the difference of squares, regardless of any coding interpretation. Since 128/125 is −1 mod both 11 and 23, both divide the defect coefficient precisely at even lifts. More sharply, over even e, v₁₁(K_e)=1+v₁₁(e/2) and v₂₃(K_e)=1+v₂₃(e/2), by the lifting-the-exponent identity. At 89 the same ratio is 53, with 53^22=−1 and 53^4=8, so its order is 44. Thus the **first** lift whose defect coefficient is divisible by the entire binary Golay number 2047=23·89 is e=44. At 31 the ratio has order 5 (128≡4,125≡1), a separate exact clock. Direct modular multiplication gives the corresponding quartet orders **20, 102, 53, 12** at 101, 103, 107, 109; these are different from the elliptic point orders and the decimal-overlap periods.

This classifies primitive bases and the first perfect-power base in the stated coefficient range, and supplies one branch at every base 2^e. It does not prove that this branch exhausts solutions at larger perfect-power bases, nor identify the coefficient clock with Golay's Frobenius clock or the digit fields of the tournament metagraph.
