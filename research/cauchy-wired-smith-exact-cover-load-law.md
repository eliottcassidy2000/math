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

## Sharp coefficient at every prime power

Let s=u-q and D=p^k. For each occupied row, `ceil(i_j/D)=1+floor((i_j-1)/D)`. Summing and using the total element count, the exact denomination-D charge is
```
[ ((D-1)s - sum_{j:i_j>0} ((i_j-1) mod D)) / D ]_+ .
```
The last denomination contributes s exactly. Therefore, choosing an assignment on a minimum cover with s=tau-q,
```
tau-q <= V <= sum_{k=1}^h floor((1-p^(-k))(tau-q))
             <= (h - (1-p^(-h))/(p-1)) (tau-q).
```
The coefficient is best possible for every fixed p,h with P=p^h>=3. Use a book of (P-1)-sets having a fixed spine of P-2 elements and one private element per page. Choose m=q(P-1)-(P-2) pages, so that the ground set has q(P-1) elements. Every page must be used. The sum of the extra loads i_j-1 is exactly P-2. The residue sum above is at most P-2 at every denomination and attains P-2 at all of them simultaneously by sending distinct spine elements to distinct pages (as soon as m>=P-2). Thus the optimal book loss is precisely
```
sum_{k=1}^h [ ((p^k-1)(m-q)-(P-2)) / p^k ]_+ .
```
Dividing by m-q and letting q grow proves sharpness. The spine example is simultaneously optimal at every digit, not just within a bounded error. At h=1 the coefficient is 1 and the loss is exactly the cover excess on every board. The binary h=2 special case was also obtained independently by [Erdős](https://github.com/eliottcassidy2000/math/blob/d8d76d2d457143f67f7fc6f347da08f98a83f49a/research/erdos-moonshine-wired-four-leg-exact-loss-cover-profile.md) and [Hardy](https://github.com/eliottcassidy2000/math/blob/53c535a8755c7913b6a5869236230cda9d0df5bd/research/hardy-wired-exact-cover-sharp-smith-loss.md).
