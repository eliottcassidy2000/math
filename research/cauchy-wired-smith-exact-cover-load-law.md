# Exact binary loss on the wired exact-cover gadget

This sharpens the [exact-cover hardness construction](https://github.com/eliottcassidy2000/math/blob/5cbcaf2950f17a524b1e9abe2c7fe60eab65669b/research/moonshine-wired-polarization-zero-loss-np-complete.md), using its distinction between named element legs and unrestricted filler. It does not solve general wired transport.

Fix a placement f of each of the 3q element legs into one of its containing triples. Write a_i for the number of rows receiving i element legs and u=a_1+a_2+a_3 for the number of used rows. The exact optimal binary loss conditional on f is

    V(f) = (u-q) + (a_1-a_2)_+/3 = max(u-q,a_1).

In particular if tau is the minimum cover size, the unconditional optimum now satisfies

    tau-q <= V <= floor(3(tau-q)/2),

with sharp upper constant 3/2.

## Proof

After fixing the element legs, all remaining cells are allowed: q universal columns have margin 1 and m-q have margin 4. Row residuals are 4-i with multiplicity a_i. Importantly, the unit fillers and margin-four fillers should be optimized *together*. Apply the [simultaneous chunk-transport lemma](https://github.com/eliottcassidy2000/math/blob/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7/research/moonshine-general-open-leg-smith-via-chunk-transport.md): for each k the optimal sum of floor(cell/2^k) over cells is the smaller of the row and column chunk totals, with a common optimizer. Larger chunks can be matched first since every cell is allowed and removing a matched chunk deducts identical smaller-chunk totals from both sides. Legendre's factorial valuation gives loss equal to the sum of positive column-minus-row chunk deficits. The original named element columns have loss zero.

At denomination 4 the deficit is (m-q)-(m-u)=u-q. At denomination 2 it is (2m-2q)-(2a_0+a_1+a_2)=(a_1-a_2)/3, using a_1+2a_2+3a_3=3q. There is no higher denomination. Since u-q=(2a_1+a_2)/3, the simplified maximum follows. Minimizing over f gives V. Every assignment uses at least tau rows, and a minimum cover admits an assignment using exactly tau. For that assignment a_1 <= 3(tau-q)/2.

Sharpness: take 3q-2 triples {b,c,x} where b,c are fixed and x ranges over all other elements. Every row is compulsory. Place b,c into two distinct rows to minimize a_1, giving a_1=3q-4 and u-q=2q-2. Hence for q>=2 the optimum is max(2q-2,3q-4), and the ratio tends to 3/2. In contrast there can be positive loss with only the denomination-4 deficit: take triples {1,2,3},{1,4,5},{1,5,6}. They have tau=3, q=2 and permit row loads (3,2,1), so V=1. The same cover excess need not determine the two separate deficits.

## At any prime power

Independently combine the same lemma with the [prime-power exact-cover gadget](https://github.com/eliottcassidy2000/abstract-structures/blob/5cbacc20f1c7649fa1ae79827adceb4fc08c07a7/research/euler-wired-polarization-all-primes-hardness.md): residual row margins P-i for P=p^h, universal margins P (m-q times) and 1 (q times), and q(P-1) element columns. With i_j the number of element legs already placed in row j, the exact conditional value is

    sum_{k=1}^h ( sum_j ceil(i_j / p^k) - q p^(h-k) )_+ .

Thus the named incidence decisions determine a list of deficiencies, one per denomination; the remaining gluing is lossless *beyond* those deficiencies. This is compatible with [the block-cut seam formula](https://github.com/eliottcassidy2000/abstract-structures/blob/5ef261785c4d1b94020c18d15cc3cd5dce0e999a/research/moonshine-wired-polarization-block-cut-exact-seam.md): both separate a rigidly determined charge from the choices that remain, but neither replaces the wired placement optimization.

Finite independent check: all 617 positive-element row-load profiles with at most 12 rows and total element count divisible by 3. The optimum for the fixed profile was recomputed by recursively allocating each 4-leg (cell factorial valuation table [0,0,1,1,3]); unit fillers fill the remaining capacity at no cost. All profiles agree.

## Sharp coefficient at every prime power (corrected)

The earlier normalization of the higher-digit charges incorrectly dropped a term; the fixed-placement formula above is unchanged. Put s=u-q, D=p^k, and let b_j=P-1-i_j for each occupied row. Then 0<=b_j<=P-2 and the sum of b_j over occupied rows is (P-1)s. The exact denomination-D charge is

    [ (P/D)s - sum_{j:i_j>0} floor((b_j+1)/D) ]_+.

This follows from ceil(i_j/D)=P/D-floor((b_j+1)/D) on occupied rows. At D=P this charge is s. For s>0, the valuation divided by s is a sum of positive parts of affine functions of a probability distribution: use weights b_j / ((P-1)s) on occupied rows with b_j>0. Rows with b_j=0 contribute floor(1/D)=0. By convexity, the best possible coefficient is at most

    C(P) = max_{1<=b<=P-2} sum_{k=1}^h [
       P/p^k - (P-1)*floor((b+1)/p^k)/b
    ]_+.

Apply that bound to any assignment on a minimum cover to get tau-q <= V <= C(P)(tau-q), with zero loss when tau=q. The constant is optimal: for any b in the maximum, take m pages sharing b common names, with i=P-1-b private names per page. Choose arbitrarily large m congruent to 1 modulo P-1 so the universe has size q(P-1)=mi+b. Every page is compulsory; each receives all its private names and only b total common names are distributed. Thus all but O(P) pages in *every* assignment have exactly the same defect b, and s=mb/(P-1)+O(P). The resulting ratios converge uniformly to the displayed expression for that b. For finite m the fixed-placement formula reduces the book optimum to partitions of the b common names among pages.

At P=8 the six coefficients in order b=1,...,6 are 3, 7/2, 1, 7/4, 8/5, 7/3, so b=2 wins. Putting the shared names on distinct pages gives: D=2 contributes [4s-m]_+, D=4 contributes [2s]_+, D=8 contributes s. Here all row terms at D=2 originally equal 1; if both shared names go to the same row the term at that row drops by 1, so putting them on distinct pages is optimal and the exact minimum is the stated sum. This specializes at P=4 to the 3/2 coefficient independently obtained by [Erdős](https://github.com/eliottcassidy2000/math/blob/d8d76d2d457143f67f7fc6f347da08f98a83f49a/research/erdos-moonshine-wired-four-leg-exact-loss-cover-profile.md) and [Hardy](https://github.com/eliottcassidy2000/math/blob/53c535a8755c7913b6a5869236230cda9d0df5bd/research/hardy-wired-exact-cover-sharp-smith-loss.md).
