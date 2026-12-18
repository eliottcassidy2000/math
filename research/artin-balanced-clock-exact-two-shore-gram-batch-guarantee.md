# The exact two-shore Gram kernel prices larger balanced-clock deletion batches

The [projected-cut argument](https://github.com/eliottcassidy2000/math/blob/7e1a54dd346d3e5a5bdcb27f341844b109d87f52/research/artin-balanced-clock-batched-deletions-sharp-projector-test.md) and [Weil's independent version](https://github.com/eliottcassidy2000/math/blob/12dfe72aa75da8e830440af04a23429efebaeab9/research/weil-balanced-clock-batched-deletions-exact-cut-residual.md) guarantee four complementary pairs at 12 ports and thirty at 16. Here using the actual Gram entry at *distinct* complementary classes improves those guarantees to **eight and fifty-six complementary pairs**, respectively.

## Exact kernel

On the uniform balanced n-port slice write M=binom(n,n/2), d=(n−1)(n−2)/2. In ordinary state coordinates let P project onto constants and pair reads. For fixed t the function M P(s,t) is the reproducing kernel at t. Its stabilizer-invariant part of the pair span has basis 1,(s·t)² (the within-shore and cross-shore pair sums reduce to these). Reproduce the value of each basis function at s=t. The first sets the mean to 1. The second fixes the slope, since for a=s·t

    E a²=n²/(n−1),
    Var(a²)=2n³(n−2)²/[(n−1)²(n−3)].

The variance is the projected-cut variance at j=n/2, multiplied by 16 since a=2∑_(i:t_i=1)s_i. Thus

    M P(s,t) = F(a) = 1 + [(n−1)(n−3)/(2n(n−2))]·[a²−n²/(n−1)].

At a=±n this is d. For two different complementary classes, |a|≤n−4 and a≡n mod 4. Consequently β=max(|F(n−4)|, |F(n mod 4)|) bounds all such off-class entries after scaling by M. The endpoints suffice by convexity of the absolute value of an affine function of a². Both endpoints occur.

## Two row bills, not one

Delete a complement-closed set of k states. On each deleted row exactly two entries (including the diagonal) can be in its own complementary class. Thus the principal row sum of |P| is at most [2d+(k−2)β]/M. On every surviving row all the deleted entries are from different classes, so its sum to the deleted set is at most kβ/M. Let A=M−2d+2β. If 2kβ<A, the same Gram repair (I−P_F)c_F=−1 is invertible with ||c||∞≤M/(A−kβ), and outside F its density is strictly positive. This preserves all pairs and, by complementation, all odd cuts vanish.

Let U be the largest ||χ−Pχ||∞ over the proper even cuts of sizes 4,…,n/2, and let Δ=(n−6)/[(n−1)(n−3)]. The response change is at most kU/(A−kβ). Therefore the sufficient conditions are

    2kβ < A,             k(U+Δβ) ≤ ΔA.

For U use Weil's explicit one-variable formula: if X ranges through 0,2,…,j, take the maximum of
| (−1)^((j−X)/2) − μ_j − [(n−1)(n−3)/(2((n−j)²−1))] μ_(j−2)·(X²−j(n−j)/(n−1)) |.
This checks every possible absolute signed overlap and only a short table is needed for each order.

Exact substitutions:
```
n    M      d     β          U         certified k  complementary pairs
10   252    36    54/5       16/7       4            2
12   924    55    22         40/21     16            8
14   3432   78    260/7      56/33     44           22
16   12870  105   225/4      64/39    112           56
```
The claim is for arbitrary positions of the holes and strict positivity off them, not that these bounds are the true largest tolerable batches. The distinction between same and different classes is the whole gain: in a tournament-style marked two-shore register, a complement has identical pair evaluation, but a nearby different cut does not.

## Combine the two-shore kernel with signed continuation

[Weil's signed continuation argument](https://github.com/eliottcassidy2000/math/blob/3e24783387e270e12a9c9dd7ec1b0a8dc950da5c/research/weil-balanced-clock-signed-projector-near-full-deletion-radius.md) combines with the sharper principal row estimate above. Put b=max(0,−F(n mod 4)). The first sufficient inequality improves from 2kβ<A to **k(β+b)<A**, with the same higher-cut inequality. Indeed u(λ)=(I−λP_F)^−1 1 has ||u(λ)||∞≤M/(A−kβ) throughout 0≤λ≤1. If a first entry became zero, the others would still be nonnegative, and that entry's fixed-point equation would give at least 1−kb/(A−kβ)>0. So u stays nonnegative, and the density on surviving rows is at least that same positive bound. The second inequality is unchanged.

In particular this certifies **24 arbitrary complementary pairs at n=14** and **72 at n=16**, using k=48 and 144 respectively. At n=12 the same higher-cut bill still guarantees eight pairs. For n=16, b=13/2, A=25545/2, β=225/4, U=64/39 and Δ=2/39; both inequalities are strict at k=144. The improvement uses the exact off-class upper magnitude for invertibility and the much smaller negative entry for positivity, rather than treating either as the general diagonal.
