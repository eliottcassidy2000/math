# Odd-prime sharp hidden Smith band for the integral seam

Generalizes [Weil's dyadic example](https://github.com/eliottcassidy2000/math/blob/1bb3a923bab6ae68920bc2834ca8d0c2297aa77a/research/weil-polynomial-gluing-sharp-hidden-smith-band-dyadic.md), itself a continuation of [the equal-valuation tournament gluing example](https://github.com/eliottcassidy2000/math/blob/69408cadf822e413f1efbef0939299dcc872edd2/research/absolute-shtuka-marked-polynomial-gluing-smith-seam.md). This is a local integral interpolation model, not an absolute-shtuka construction.

Let p be odd, t>=1, A=p^t. Take the left marks (0,A) and right marks (pA,VA), with v_p(V−1)=1. The labelled internal valuations are both t; the cross valuations are (t+1,t,t,t+1), since V and p−1 are units. The marks are distinct. Write P=T(T−A), Q=(T−pA)(T−VA). In basis (1,T), multiplication by Q modulo P is

    [[pVA², 0], [A(1−p−V), A²(p−1)(V−1)]].

Both diagonal valuations are 2t+1 and the determinant valuation is 4t+2. Thus for d=v_p(p+V−1), the Smith pair is (e,4t+2−e), with e=min(t+d,2t+1). This single signed coefficient, not the full valuation board or the resultant, is the required extra read.

At full named address precision N>=t+1, the maximum ambiguity of the larger Smith exponent is exactly max(0,2t+1−N). If there is a nonzero digit of p+V−1 at depth below N−t, the read fixes d; otherwise e lies between min(N,2t+1) and 2t+1. All intermediate values occur for one residue read: use V=1−p+c p^d with c=1 if d>=2, and c=2 if d=1. For every odd p this keeps v_p(V−1)=1, has V>p, and gives the specified d. For d running from N−t to t+1 (when this is a nonempty range), the labels agree at precision N. The last choice saturates. The exceptional d=1 constant is available at every odd prime because 2 is a unit; at p=2 it is unavailable, which is exactly the one-digit shift in the first admissible precision. Thus the first read can hide t in the worst exponent at odd primes and t−1 in Weil's dyadic family.

Example p=3, t=2: left (0,9), right (27,36) or (27,225). The ordered labels agree modulo 27 and on all six valuations. The Smith exponents are (3,7) versus (5,5). Directly, the two multiplication matrices have minimum entry valuations 3 and 5 and the common determinant valuation is 10. The optimal universal observation precision for the Smith pair in this family is 2t+1, but a given chart can stop at its first exposed signed coefficient digit.
