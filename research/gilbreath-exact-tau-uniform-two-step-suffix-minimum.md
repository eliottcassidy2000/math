# Exact two-append no-overload criterion by suffix minimum mass

This sharpens the [uniform matching test](https://github.com/eliottcassidy2000/math/blob/002fee8d6e7b83c2783ce7e81042fd02d5616d78/research/gilbreath-two-step-uniform-right-edge-matching.md) and agrees with the independent [Gauss width163](https://github.com/eliottcassidy2000/math/blob/cd95e9cd6e338689cf7cf2871f2e45ae535ce688/research/gauss-gilbreath-million-two-append-width-163.md) and [Euler full-aperture](https://github.com/eliottcassidy2000/math/blob/a0317e450ae7e16d36030b7cf263f1a3b02d5ae8/research/euler-gilbreath-two-appends-full-aperture-width-163.md) results. The matching is the inexpensive first pass; the exact suffix functional is needed on just **15** old edges of the entire million-prefix panel.

## Exact uniform criterion

For any nonnegative driver list b of length l let
    tau(b) = min_(z>=0) (z + y_1 + ... + y_l),
    y_0=z, y_(j+1)=|y_j-b_j|.
The last value is included; tau(empty)=0. The minimum is attained at an integer 0<=z<=sum b, since beyond sum b every fold merely subtracts and the sum increases. Weighted disjoint matching gives the earlier lower bound M<=tau. It can be strict, e.g. b=[0,1,0] gives M=1,tau=2.

Suppose the old edge d is nonempty, d_0>=1, and its exact aperture is the full interval [0,C_0] (equivalently the old no-overload condition). Then **every positive first gap in this aperture produces a new no-overload edge if and only if**
    d_i <= 1 + tau(d_(i+2),...,d_(m-1))       for every i<m.
(The empty suffix is interpreted as above.) For the forward direction of certification, write y_i-y_(i+1)<=d_i and the remaining future mass sum_(j>=i+2)y_j>=tau of that suffix, exactly the same telescoping as the matching proof. The final y_m<=1 follows from the old aperture. For necessity take any i<=m-2 violating the test, choose a minimizing input z for the suffix from i+2, and set
    x = sum_(j=0..i+1) d_j + z.
It lies in the old aperture and is positive because d_0>=1. On the initial branch through i+2 all folds simply subtract. Thus y_i=d_i+d_(i+1)+z, y_(i+1)=d_(i+1)+z, y_(i+2)=z. The exact difference y_i-y_(i+1)=d_i produces an overload. At the last old driver i=m-1 the criterion is automatic from old no-overload. This proves necessity with the *same actual first gap*, not separately chosen local heights.

When every new edge in the first aperture is overload-free, the exact largest common second interval [0,K] is
    K = 1 + min_(1<=x<=C_0) (sum_(j=0..m) y_j(x)).
This differs from tau(d)+1 only if minimizing at x=0 is essential. A finite truncation of the old driver suffix can be used in the sufficient direction, because further outputs are nonnegative; no assumptions on their signs are made. If a new overloaded edge happens to have its only hole at zero (prime29 exception), positive-gap robustness can survive even though the exact *no-overload* condition fails.

## Linear-time-in-height min-plus computation

Let F_i(z) be the total future height including z at depth i. Then
    F_m(z)=z,
    F_i(z)=z+F_(i+1)(|z-d_i|).
This is a single marked integral recurrence, not an independent interval optimization. If S_i=sum d from i onwards, keep only integer z in [0,S_i+1]. Beyond that range the function is affine with slope m-i+1 (every fold subtracts). Thus a backward table gives every exact suffix minimum with O(sum_i(1+S_i)) operations and O(1+S_0) working space. On a binary suffix, an even simpler formula is available: for z=0 or1 the outputs are complementary prefix XOR words, and any z>=2 has pointwise output at least the same-parity start (for a prefix containing c ones, the output is z-c if z>=c, otherwise (c-z) mod2). Hence the binary minimum is min(weight of prefix XOR,L+1-weight). The bit-plane/Ferrers cost and absolute signed head are separated without losing their common boundary state.

## Actual replay

On the first 1,048,576 appended half-gaps from prime3, old edge scan width163:
- Moving front <=146 guarantees all deeper old drivers binary.
- Weighted disjoint matching pays all inequalities and next-second-gap caps except at 15 prefixes (after handling prime29's positive-gap special case).
- Exact suffix minima pay all the remaining 15. Examples (old prefix index, required mass, matching, exact suffix mass): 149686:73,69,99; 271740:68,64,81; 325849:76,67,85; 491234:73,65,93; 523606:68,49,68.
- At width162, the exact functional misses just the cap at old prefix523606 (prime7,743,223), by one. Actual first gap1 gives cumulative new mass67 on that truncation, then width163 gives68. The actual second gap is69. This shows sharpness for this clipped robust payment test, not failure of the true full-edge rectangle.

The same data gives all possible positive first gaps in the old aperture and all positive second gaps up to the actual second next one. The only early no-overload failure is the already proved harmless prime29 hole at zero. This independent hybrid computation uses the exact conditional signs only on 15 residual profiles, whereas the cheaper matching lower bound pays more than 99.998% of the million prefixes. It is a concrete demonstration of adaptive retention of the two comparison techniques, with no independent local choices.

The infinite theorem would need to recharge enough matching mass or exact suffix minimum as the prefix grows. The characterization isolates the genuinely exact two-step obstruction: if the suffix minimum falls below a named old driver, it yields an actual adversarial first input by the rising-branch formula above. It turns a potential abstract discrepancy into a specified generated path, and keeps the absolute comparison object integral.
