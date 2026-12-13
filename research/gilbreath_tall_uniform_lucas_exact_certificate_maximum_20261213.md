# Exact worst-case certificate length for uniformly spaced tall Lucas bands

Start with the [two parity thresholds](https://github.com/eliottcassidy2000/math/commit/bf632ad9c310e8313a1aee73ff65d9e80913d80a) and the [uniform two-register decoder](https://github.com/eliottcassidy2000/math/commit/4aa7b24b43ac5eb1cc44db647ec933514d66261a). Let an even number K≥2 of equal-length windows start at 0,d,…,(K−1)d, with a≥(K−1)d. The common core has c=a−(K−1)d marks. This includes Lucas start masks d(K−1) where both d and K are powers of two. For the unrestricted binary box, the sharp maxima of minimum known-word certificates are
```
cold: dK;
hot:  c + d(3K/2−2) + 1.
```
For K≥4 the hot maximum is larger, giving a+(K/2−1)d+1. The 42-site case (K,d,a)=(4,2,36) gives 39; this does not contradict worst-case learning taking all 42 reads or a known prime instance having a one-mark veto.

Let X=max{j:L_j=0}, default 0, and Y=min{j:R_j=0}, default K, where L_j and R_j are the d-mark gap ANDs indexed j=1,…,K−1. The wing output is hot iff Y>X and Y−X is odd. Disclosing an all-one block costs d, while disclosing a zero block costs one. Every undetermined block can still take either value, independently of the others.

**Cold maximum.** A core zero is a one-mark certificate. If Y≤X, showing the two blocking wing zeros suffices. Otherwise X,Y have the same parity. Certify L_X=0 if X>0 and R_Y=0 if Y<K. Fix all L_j of parity opposite to X above X, and all R_j of parity opposite to Y below Y, to one. This forces equal parity in every completion. If X and Y are even, the number of one-blocks read is K/2+(Y−X)/2; each nonboundary zero reduces this by at least one relative to K, paying for its own one-bit cost. If X,Y are odd, the analogous count is at most K−2, again covering two zero bits. Thus dK suffices. It is necessary on the all-one word: changing only an odd-indexed wing block to zero toggles the output, so all marks of those K blocks must be disclosed.

**Hot upper bound.** All core marks are needed. By reflection take X odd and Y even. Fix L_X=0, all L_j with j>X to one, all R_j with j≤X to one, all odd R_j with X<j<Y to one, and R_Y=0 if Y<K. Every completion still has even Y'>X. The number of one-blocks read is K−1 plus the number of odd j strictly between X and Y, at most 3K/2−2. If Y<K it falls by at least one, paying for the extra zero reveal. Hence the stated bound.

**Hot lower bound.** Take an all-one core and wings with exactly one zero, in L_1. It must be disclosed, because changing it back produces the cold all-one word. For a certificate put t=max X' over its allowed completions. The all-ones right wing is allowed, hence t must be odd. The right rank also has to be even and exceed t. On the left, every j>t and every even j≤t must thus be certified one: any undisclosed such block can be the unique additional zero, giving X'=j and contradicting the threshold or parity. On the right every j≤t and every odd j>t must be certified one by the same argument. Altogether these are K−1 + K/2−1=3K/2−2 one-blocks (independently of the odd t). Include the compulsory core and the one zero mark, proving sharpness.
