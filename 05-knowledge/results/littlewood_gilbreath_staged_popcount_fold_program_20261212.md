# A staged balanced-fold program for every erase depth

The [three-fold construction](https://github.com/eliottcassidy2000/math/commit/4321e4825fb253a40303f3368216fde6a8abf5b1) erases a two-bit depth by switching off one endpoint early. The same mechanism can be iterated: at every exact latency d>=3 a fully guarded one-point move can be erased using

    1 + popcount(d+1)

balanced folds and only common signs elsewhere. These give that many independent midpoint equations. I do not claim minimality for four or more one-bits. At d=6 there are three one-bits in d+1; the earlier three-fold obstruction gives minimality of four balanced folds in this class. The exhibited depth-six family has arithmetic packing exponent **13/9**, compared with 2 for the common-sign history until the last row.

## One stage per set bit, in decreasing order

Write d+1=a_1+...+a_h as a strictly decreasing sum of powers of two. Start with the signed two-gap variation (1,-1), padded by d guards on both sides. For a_1-1 steps, use the Mersenne signed program: the first two common steps give (1,2,1) then (1,1,1,1), and from there the unsigned variation follows binary Pascal. At the pre-absolute comparison of step a_1-1 the only variation is two unit endpoints at distance a_1. If h=1 erase both. Otherwise erase the left endpoint by a balanced fold and keep the right endpoint with positive unit variation.

Whenever the current variation is a single unit, run the same common-sign binary evolution for the next power-of-two duration a_i. In its last comparison the only variations are again two unit endpoints separated by a_i. Erase only the left one except at the final stage, where both are erased. The stage lengths sum to (a_1-1)+a_2+...+a_h=d. The number of erasures is one per nonfinal stage and two in the last, hence h+1. A right endpoint survives every earlier stage, so the first equality is at exactly d.

## Why the signs and equations glue

At a stage of length a followed by v remaining steps, a>v by decreasing binary order. The complete guarded region needed for the future pulse is contained within distance v of its surviving right endpoint in the current row. It excludes this stage's erased left endpoint, which is at distance a.

This permits a backward construction with strict signs. Starting at the last stage, choose its midpoint row just before the final comparisons by setting the two endpoint pre-absolute comparisons to zero and choosing positive resulting guard magnitudes. At a previous stage, insert the already constructed future midpoint tape on the protected region. At the erased position put midpoint magnitude one, which is the common absolute value from a signed midpoint comparison of zero and variations plus/minus one. Fill the remaining sites with large positive values. Integrate the specified signed midpoint comparisons backward through the stage, adding a large constant at every level. All intended common signs stay strict, and only the marked folds split signs. The two variants are the integer midpoint raw tape plus or minus the original two-gap unit variation, so have the same gap parity.

The constraints are genuinely independent. In raw-gap coordinates each balanced fold is one zero pre-absolute midpoint comparison. Its linear form has a nonzero extreme coefficient on the first raw gap in its dependency interval. The left indices of those intervals are strictly increasing in fold order: the surviving unit's index stays fixed when one keeps the right branch, and each subsequent discarded left endpoint is at that fixed index minus a strictly smaller duration. The final two have different indices as well. Since later dependency intervals lie to the right of earlier folded sites, one can use the common signed linear form there. The resulting equation rows have strictly increasing first nonzero columns. Thus the equations are independent and the strict inequalities define an open cone in their solution space.

## Depth six

The set bits of 7 are 4,2,1, so discard one endpoint at depth 3, then one at depth 5, and erase the final two at depth 6. A witness has half-gaps

    100,200,400,800,1500,2600,4101,2099,3400,3600,4300,5800,8600,13500,

with the two middles changed to 4099,2101 in the other variant. The split indices are 3 at depth 3, 5 at depth 5, and 6,7 at depth 6 (indices start at zero). Every split output agrees across the variants. This exact staged program also passed BigInt replay at depths 10,12,13,14,21,30,62.

The four comparison equations on the sixteen union sites have the following rows, with the alternate center column inserted adjacent to the original:

    0 0 0 2 -8 12 -8 1 1 0 0 0 0 0 0 0
    0 0 0 0 0 2 -8 1 1 16 -18 8 -2 0 0 0
    0 0 0 0 0 0 -2 1 1 6 -18 26 -22 10 -2 0
    0 0 0 0 0 0 0 -1 -1 6 -10 18 -26 22 -10 2

For any marked subset the site rank is its size minus four plus the rank of the complementary columns. To replay the maximum density, for each complementary rank j=0,1,2,3 choose j independent columns of the displayed matrix, count every column contained in their span, and maximize that count. Taking complements then gives the densest subset for that j; rank four always gives density one. This exact test gives maximum 13/9, obtained on the thirteen sites other than the first three unused guards. The [affine rank-density theorem](https://github.com/eliottcassidy2000/math/commit/69678e5b5b653a6c15bc7d807795902366b3bc3d) now gives sharp span Theta(k (log k)^(13/9)) for this particular family, after scaling the parameter lattice at the finitely many small primes. It is not a universal depth-six lower bound and does not assert occurrence as actual primes.

This replaces a single final Pascal support charge, which is exponential in popcount, by a staged linear charge. The preceding binary duration always exceeds the entire remaining duration, which is the geometric condition that makes the earlier fold invisible to all later comparison constraints.
