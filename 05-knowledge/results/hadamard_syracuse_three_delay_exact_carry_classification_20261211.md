# Three Syracuse delays are injective; four are the first excess that can alias

Use the [binary-weight carry compiler](https://github.com/eliottcassidy2000/math/commit/615d1b99684e33c1b1f326b2542b4f771294bd93). Set t=3/2 and use zero-based delay positions a≤b≤c in {0,...,k−1}. For three extra delays the normalized address is 4t^a+2t^b+t^c modulo 3^k.

**Theorem.** All M=binom(k+2,3) addresses are distinct mod 3^k. At precision 3^(k−1), for k>=2 there are P=binom(k−1,2)+2 double fibers and Q=k−2 triple fibers, with everything else singleton. For k=1 there is just one address. In particular the uniform conditioned primitive energy at k>=2 is exactly

    (M - binom(k-1,2) - 3k + 4)/M^2.

Because zero, one and two extra delays are also injective, while the carry compiler exhibits aliases at four, four is the first excess with a full-conductor alias.

## Leading layer and the final digit

Sort addresses by leading valuation j. For j<k−1, division by t^j gives a word mod 3^h, where h=k−j>=2. The same list also applies at j=k−1 with h=1 and empty ranges removed:

    all distinct:  4+2t^u+t^v,  1<=u<v<=h−1;
    first double:  4+t^v,      1<=v<=h−1, j>=1, or 5 for j>=1;
    second double: 4+2t^u,     2<=u<=h;
    all triple:    7=4+2t.

The second entry 5 comes from 6t^(j−1)+t^j. Second doubles carry 3t^b into 2t^(b+1), and all triples supply the otherwise missing u=1 endpoint. The word 5 has a distinct leading residue mod 3; for every other word subtract 4. The resulting 1 and 2 coefficients at the first occupied position are distinct mod 3. Among words starting with 2 at the same position, removing that term leaves either zero or t^v with v<h, all distinct mod 3^h. This proves injectivity.

One digit less, for each h>=2 there are h−2 pairs from deleting the last term t^(h−1) in a two-term remainder. Also the pure 2 terms at u=h−1 and h merge, and the pure 1 term at v=h−1 joins them iff j>=1. Thus there is one further pair at j=0 and a triple for each j=1,...,k−2. Finally the two addresses at j=k−1 merge into zero at the lower precision, giving one more pair. The valuation blocks cannot otherwise mix. Sum over h and obtain P and Q. Each unordered alias contributes −1/M² to the normalized primitive energy by the Ramanujan average; a triple contains three such pairs. This gives the formula. A full residue replay for k=2 through 12 verified the stated fiber counts.

This is an exact analysis of the conditioned geometric law. It neither assumes true Syracuse paths are random nor proves Collatz convergence.
