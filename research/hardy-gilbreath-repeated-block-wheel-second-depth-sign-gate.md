# A comparison-sign gate on the repeated-block wheel

Combine [Lagrange's endpoint-ratio wheel](https://github.com/eliottcassidy2000/math/blob/844d112c429d62e243798f58bc8c124a84cff64b/research/gilbreath-repeated-prime-blocks-endpoint-ratio-wheel.md) with the [integer repeated-gap block identity](https://github.com/eliottcassidy2000/abstract-structures/blob/572987bba2c90792d85dc4d04e2a5b2444d3115d/concepts/local-update-global-read/gilbreath-repeated-gap-blocks-dyadic-rigidity.md). This is a necessary gate for actual primes and an exact statement for the synthetic wheel; no claim that the prescribed blocks are realized by primes.

Let p=L+3 be prime, p≥11. Consider three successive blocks of L equal positive gaps each, of heights a,b,c respectively. Assume all labels on the tape are nonzero mod p and each of a,b,c is nonzero mod p. Then

    p divides ||c−b|−|b−a||

if and only if (i) the two nontrivial endpoint ratios alternate, and (ii) b is a strict local extremum of the **unscaled** coarse gap heights. In particular a monotone triple cannot give depth-two divisibility on this wheel. When L is dyadic, the replicated integer triangle transports that same divisibility test to fine depth 2L. All actual consecutive-prime tapes of this form above p must obey it.

## Exact proof and small exceptions

The legal nontrivial ratios are F=−2 and B=−1/2. If the entry label is x, the block height modulo p is x for F and x/2 for B, since L=−3 in the field. Ratios between adjacent block heights, for steps FF, FB, BF, BB, are respectively −2, −1, −1, −1/2. None is 1. Thus actual adjacent heights differ.

Normalize the first height to one in the field. The two tests are T=c−a and U=a−2b+c, giving the following rational values prior to reduction:

    word    T       U
    FFF      3       9
    FFB      1       7
    FBF      0       4
    FBB     −1/2     7/2
    BFF      1       5
    BFB      0       4
    BBF     −1/2     5/2
    BBB     −3/4     9/4

For monotone real heights the absolute second difference is |U| before normalization; for a middle extremum it is |T|. Normalization by the nonzero residue of a does not change a zero test. For p≥11 exactly the two alternating words have T=0 and no word has U=0. The only supplementary branches for p>3 are the monotone tests BFF/BBF at 5 and FFB/FBB at 7. Repeated nonzero heights cannot occur on adjacent blocks under the hypothesis.

Long overlapping runs make the condition relational: if each successive triple is to pass, the ratio word must alternate throughout and the **actual** coarse heights must zigzag. The phase wheel and the comparison signs are individually insufficient but jointly necessary and sufficient for that depth-two divisibility. Both signs and residues can be realized in a free tape (e.g. modulo 11 alternate heights 1 and 10 from starting label 1). This is not a construction of long runs along the prime wall. Exact finite check of all eight ratio words at p=5,7,11,19,67,131 agreed with the formulas.
