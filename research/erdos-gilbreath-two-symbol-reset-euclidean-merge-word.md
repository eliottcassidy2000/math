# The two-symbol Gilbreath wall reset has a Euclidean merge word

The [gcd criterion](littlewood-gilbreath-controlled-reset-alphabet-gcd.md) shows that a freely controlled alphabet {b,r}, 1≤b<r, can reduce the odd-wall state interval 0,...,r−1 to its first gcd-sized block. An explicit short word comes from merging two arithmetic progressions. This is a controlled absolute-difference calculation, not a claim about Rule 30 or the occurrence of a word in the prime column.

Suppose first gcd(b,r)=1. List the proper positive multiples of b and of r below br in increasing order. Write b for a multiple of b, r for a multiple of r. The resulting word of length **r+b−2** resets every state to zero. For example {3,11} gives `3,3,3,11,3,3,3,3,11,3,3,3`. For gcd g>1 apply the same word to the normalized symbols b/g,r/g and restore the symbols' scale; this reaches the first g-block in (b+r)/g−2 steps.

## Euclidean proof of the word

The symbol c acts by f_c(y)=max(y−c,c−y−1). Write r=qb+a with 0<a<b for b>1. Let B=f_b and R=f_r. The initial block of q B's maps the whole r-cap exactly to the b-cap 0,...,b−1: this prefix is preserved bijectively, and every larger state subtracts b until entering it. On the b-cap the identity

    B^q R = f_a

holds (apply R first). If y<a, the intermediate R-state qb+a−1−y just subtracts b on each of q steps. If y≥a, it subtracts b on the first q−1 steps, then reflects on the last. An additional B on the b-cap is the full reversal of that cap, i.e. its f_b.

In the merge word each of the b−1 copies of R is followed by q B's and possibly one extra B. The extra B occurs exactly when a proper multiple of b lies between j a and (j+1)a, where j labels the current R in order; the final common endpoint ab is excluded. This follows by subtracting q from the floor difference between (j+1)r/b and jr/b. Hence after prefix compression the induced word on the b-cap is exactly the merge word for {a,b}. Euclidean descent proves the reset, with base b=1 (r−1 copies of the symbol 1). Normalizing the gcd uses the aligned block action in the gcd criterion.

## Sharp cases and tested frontier

* For b=1 each f_b folds at most one pair, so r−1 is necessary. For b=r−1 it also folds at most one pair. Moreover every application of b removes state r−1 from the image; another contraction needs an intervening r to put that state back. Thus r−1 contractions require r−2 intervening reversals, and 2r−3 is exact.
* For b=2 and odd r=2m+1, follow the original adjacent-state cuts 1 and r−1 until the first of the two is killed. At every time before that, one is even with cut label 2e and the other is odd with label 2o+1. Under r the pair of coordinates becomes (m−o,m−e), preserving e−o. Under 2 it becomes (e−1,max(0,o−1)), so e−o decreases by at most one. It starts at m and ends at −o when the first cut dies. At least m+o symbols 2 have been spent. For the surviving odd cut use the potential m−o (for an even surviving cut use e). This potential is unchanged under r and falls by at most one per symbol 2, so at least m−o more symbols 2 are needed. The surviving odd cut also requires an r to change parity before it can die. Thus at least 2m+1=r symbols are needed, matching the merge word.
* Breadth-first search on consecutive state intervals verifies **all 1,965 coprime pairs through r=80**: the minimum to any singleton and the minimum to zero both equal r+b−2. This is evidence for the general lower bound, not its proof. The Euclidean argument above proves the upper bound for all pairs.

The interval check uses an exact state space: a consecutive integer interval always maps to an interval under f_c; the maximum is the larger of the two endpoint images, while the minimum is zero if the interval contains the fold cut c and otherwise is the smaller endpoint image. Stop at the first singleton for the first metric, or exactly {0} for the second.
