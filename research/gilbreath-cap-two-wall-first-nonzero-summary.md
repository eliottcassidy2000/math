# At cap two the first nonzero half-height decides the wall block

Start a block of D wall updates with the odd wall entry 1 and the adjoining interior of even entries twice a half-height tape. Assume only the length-D adjoining cone's initial half-heights are in {0,1,2}. No cap is needed outside this block of leaves. Write L for the index of its first 1, taking L=D if absent, and b_i=1 when the half-height at i is 2. All D wall updates are safe if and only if
```
b_0=b_1=...=b_(L−1)=0.
```
Indeed a wall update while the wall is 1 is safe exactly when the adjoining half-height is 0 or 1. After depth L every adjoining hull contains the first 1, so [the cap-two binary-hull law](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_top_height_binary_hull_exact_cooling_law.md) forbids 2. Before depth L the height/two read is the lower-triangular Pascal transform of the prefix b. Its diagonal is one, so all those reads vanish iff b is zero. More strongly the first breach in this window occurs at the first 2 preceding the first 1: its earlier leaves are zero and it has coefficient one at its own depth.

At cap three this first-odd shield does not hold for height two; at cap two nothing here proves the cap on a prime cone. The result isolates the exact missing finite read once that cap is available.

## Composable certificate and sharp contact count

The three reports for a contiguous input block are: all zero; first nonzero is one; first nonzero is two. The summary of a concatenation is the first nonzero summary of its pieces, in order. In the last case retain the position of that symbol to give the first failing update; in the middle case no later position matters. Thus the proof does not require successive rows, or a bound on leaves outside the finite cone.

If the input is accessed by independent exact point reads and no additional promise on the block is known, the worst case needs D reads. On an all-zero block, an unread position could instead be 2; every earlier position would still be zero and the wall would fail there. More generally the cold all-zero prefix of any certificate cannot be certified from an XOR on sparse Lucas support alone. This lower bound concerns point reads, not precomputed aggregate interval summaries, and remains valid with an otherwise arbitrary hot exterior.
