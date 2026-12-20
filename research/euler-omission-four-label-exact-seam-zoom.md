# Exact two-sided zoom law at the marked four-label seam

The [four largest marked cells](https://github.com/eliottcassidy2000/math/blob/3f40efec25810175eb0483943b117da84cfed6c5/research/erdos-omission-four-label-marked-seam-four-largest-cells.md) identify a tie at the two sides of the interior point 1. The tie is stronger than equality of masses: at every depth h≥2 the **entire** conditional laws of the scaled distance 2^h |Y−1| on the two half intervals are identical, and independent of h. A fixed six-state row gives this zoom law at all resolutions.

Use the integer matrices M_0,M_1, coordinate reversal J and terminal column w=(3,1,2,2,1,3) from the marked carry law. Number states from zero. The right cylinder uses initial row e_1 and the word 0^h. The left uses e_0 and 1^h; reflect the fractional suffix on the left so that it reports distance rather than position. The two rows after orientation are
```
 e_1 M_0^h = e_0 M_1^h J
           = 4·6^(h−2) (0,0,0,6,1,0),   h≥2.
```
Indeed after the first bit the rows are 4e_3 and 4(e_3+e_4), and e_4 M_0=0. A second step produces the shared row, which is a left eigenvector of M_0 with eigenvalue 6. Reflection of binary tails is valid off the null set of dyadic endpoints. Thus, writing r=(0,0,0,6,1,0), the common conditional mass of any k-bit distance prefix b is r M_b w/(13·8^k). In particular the marked side is exactly fair and independent of the rescaled distance inside any of the centered dyadic windows.

Let F be this common distance distribution function on [0,1]. It satisfies F(x/2)=(3/4)F(x), since rM_0=6r. The outer shell starts from the row rM_1=(0,0,4,0,0,6), whose dot product with w is 26. Hence the number of initial zeros has the exact geometric law Pr(K=k)=(1/4)(3/4)^k; conditional on K, the suffix after the first one has the same matrix law, with row rM_1 and denominator 26. This retains both the radius and the side rather than identifying them in the fractional quotient.

For any radius 0<epsilon≤1/4 write epsilon=2^(-h)t, 1/2<t≤1 and h≥2. The exact centered mass is
```
Pr(|Y−1|≤epsilon) = (13/18)(3/4)^h F(t).
```
Thus the normalized local mass at 1 has an exactly periodic factor in log radius, with exponent log_2(4/3). That factor is nonconstant: the zoom measure is singular, because it is a scaled restriction of the singular four-label law, whereas a constant factor would force F(t)=t^(log_2(4/3)) throughout the phase interval and by scaling on [0,1]. This concerns the reference deficit and not either unrestricted Erdős problem.
