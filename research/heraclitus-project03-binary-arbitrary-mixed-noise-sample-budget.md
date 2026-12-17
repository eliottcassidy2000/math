# Binary Project 03 sampling: the exact budget for any number of wrong or erased times

Extend [the one-wrong-sample binary exception](https://github.com/eliottcassidy2000/absolute-shtuka/blob/49559db16086ab2260de01f6a93e4f93aefd0bf9/sources/project03-cluster-one-wrong-sample-at-clean-precision.md) from one error to arbitrary noise. For three distinct odd 2-adic roots y_n=sum_i a_i x_i^n, take each distinct nonnegative sample time at the clean sharp precision t+D, where D is the largest inverse denominator depth of the first three samples and coefficients are recovered modulo 2^t, t>=1. Each read may return an arbitrary residue when wrong. Let r be the number of such errors and f the number of flagged erasures; set e=2r+f.

**Exact universal bank classification.** If n_0,n_1,n_2,n_3 count the sample times in the four classes mod 4, a fixed bank works for every triple of odd roots if and only if the sum of its two smallest class counts is at least e+1. Thus the smallest number of reads is
```
2e+2  if e is odd;
2e+3  if e is even.
```
Consecutive times attain it. In particular r wrong reads with no erasures cost exactly 4r+3 samples, including the clean three and one-wrong seven. The lower bound allows arbitrary nonconsecutive times; class repetitions use distinct physical times.

**Proof.** At precision t+D, codewords for unequal target coefficient vectors must differ in at least 2r+f+1 places. This is equivalent to being able to erase any e positions: in the reverse direction, remove flagged positions, then distribute the remaining disagreements between two candidate transcripts with at most r changes each. This argument works even though different high-digit lifts can represent the same target.

The coefficient row for time n is given by the remainder of X^n modulo the monic characteristic polynomial of the three roots, expressed on the clean first-three row basis. Mod 2 this is X^n in F_2[X]/((X−1)^3). There X⁴=1 and the four consecutive rows have the sole relation that their sum is zero. After any e erasures, the given class-count condition leaves at least three classes. Their rows yield an invertible matrix over Z_2 on the first-three basis, so one can recover the clean samples at the same precision and invoke the sharp clean inverse.

For necessity, it already fails for the single triple (1,3,5), with D=3. At modulus 16 every row repeats by time class mod 4. For any two classes there is a primitive mod-16 coefficient vector annihilating both: for the two even classes take (0,1,−1), for the odd classes multiply coefficients by suitable odd root powers, and for a mixed pair shift to times 0 and odd d and solve (3^d−1)b=−(5^d−1) (mod 16), with c=1 and a=−b−1. The gcd on the left is 2. Scaling by 2^(t−1) makes such a vector give the same samples as zero on both classes at precision t+3, though the requested targets differ. If the two smallest classes contain at most e samples, erase them and these two targets are indistinguishable.

Finally let k=e+1 and order the class counts a<=b<=c<=d. If a+b>=k, then b>=ceil(k/2) and total reads >=k+2ceil(k/2). Equality is achieved by the counts (floor(k/2),ceil(k/2),ceil(k/2),ceil(k/2)), realized by a consecutive bank. As with the [original Project 03 exact-vanishing declaration](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M97048.lean#L9-L13), these are sequence values, not arbitrary projective-gate answers. The noisy model and its optimality are an extension, not part of the Lean theorem.
