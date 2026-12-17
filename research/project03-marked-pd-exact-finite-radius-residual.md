# Exact finite-radius residual of the marked PD spine

Let (P_i) have PD(0,2), and conditional on these masses put independent Exp(P_i) position marks on the pieces. Radius is in units absorbing 2π². Write R(u) for the sum of masses with marks greater than u. The [far-spine Gamma limit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2741916e42a4625a234a9153c39cc00e78943ba9/sources/project03-marked-spine-far-residual-gamma-process.md) has the following exact finite-radius version for every u>0:
```
P(R(u)=1) = e^(−u),
f_R(r) = r e^(−ur) [2u+u²(1−r)],  0<r<1.
```
In particular the total variation distance from uR(u) to Gamma(2,1) is **4e^(−2)/u+e^(−u)** for u≥2, and (1+u)e^(−u) for 0<u≤2.

## Poisson split at fixed total

Use the gamma-Poisson construction of the [marked-PD model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/577c9aa18aa62378486e6af98f4e1703e93ace36/sources/heraclitus-project03-large-total-spatially-marked-pd-law.md): the points of intensity 2e^(−a)da/a conditioned to have total 1 give PD(0,2). Give a point of size a its independent Exp(a) mark. Before conditioning on the total, the unread and read clouds at u are independent with intensities
```
2e^(−(1+u)a)/a da,      2e^(−a)(1−e^(−ua))/a da.
```
The unread total is Gamma(2,1+u). The read total has atom (1+u)^(−2) at zero and density (1+u)^(−2)e^(−s)(2u+u²s) at s>0: its Laplace transform is [(1+u+z)/((1+z)(1+u))]². Multiply the unread density at r by the read density at 1−r, then divide by the total density at 1, which is e^(−1). Using the read atom instead gives the mass at r=1. This proves the finite-radius law.

The density of uR(u) on 0<y<u is y e^(−y)[1+(2−y)/u]. Relative to Gamma(2,1), the difference on this interval is positive precisely when y<2, and the atom at u contributes positive mass e^(−u). The derivative of y²e^(−y) is (2−y)y e^(−y), giving the stated total variation exactly, including when u<2.

## The observed partition is the shrinking-depth crossover

Given R(u)=r<1, rescale the masses already seen to sum to one. This observed partition has exactly the [finite crossover law](https://github.com/eliottcassidy2000/math/blob/701ddf79750bc40da6fe485572e6a7f920049543/research/project03-marked-spine-shrinking-depth-crossover.md) with parameter c=u(1−r): in the read cloud condition its total to be s=1−r, substitute a_i=s b_i, and drop the common factor e^(−s). The remaining product factors are 2(1−e^(−c b_i))/b_i, with the same simplex normalization 2c+c². The unread partition, divided by r, is independently PD(0,2). This conditional independence is exact because each cloud is separately conditioned on its own total. The point r=1 means there is no observed partition.

The fixed-depth and shrinking-depth limits thus use the same partition law *in different roles*: the latter describes the pieces already exposed at a finite radius in the former, but only after conditioning on the observed mass. This is all within the marked limiting model.
