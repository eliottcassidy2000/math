# Sharp three-point distortion between fixed-mass prime moment reads

Use the [first-differing-prime comparison](https://github.com/eliottcassidy2000/math/blob/d6ff0ecd35e77681359cb7613d0f6ab523f3c5aa/research/shannon-gilbreath-crt-sharp-cross-order-holder-dictionary.md). For orders 2≤k<l on one cubic-spaced fixed-mass fiber, put α=4/3, β=k−1+α and θ=(α−1)/(αβ−k−1). For three distinct paths X,Y,Z, write T=D_k(X,Y)/D_k(X,Z). The change of read is quasisymmetric, with

    D_l(X,Y)/D_l(X,Z) ≤ A max(T,T^(1+(l−k)θ)).

Both powers are sharp. This is before imposing the optimizer score.

For a pair with common-fork remaining mass s, the previous comparison gives D_l ≍ s^(l−k)D_k and s^(k+1)≲D_k≲s^β. For the two pairs based at X, write their masses as s and u. If they fork at the same node the ratios are comparable; if Y forks deeper the scale change only reduces its ratio by a factor at most one, up to universal constants. If Y forks earlier, then u≤B s^α. Thus T≳s^(k+1)/u^β and (s/u)≲(s^(k+1)/u^β)^θ using that inequality between u and s. Multiplying T by (s/u)^(l−k) proves the bound.

For sharpness at large T, in the actual-prime annulus tree take X and Y on neighboring children whose shifted denominators differ by O(log(1/s)), as guaranteed by the prime count there. Have Z split from X one level later, with their grandchild denominators in separated annulus subbands. Then u≍s^α, D_k(X,Y)=s^(k+1+o(1)), and D_k(X,Z)≍u^β. Taking logarithms of both ratios gives exactly the displayed large-T exponent. For small T choose Z instead on a separated sibling of X in the first annulus. The two forks now have the same mass; the order-l ratio is comparable to T, which tends to zero. This forbids any larger small-T power.
