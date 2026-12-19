# The Stern leftover's fractional endpoints recover a hidden unit carry

The [Stern padding identity](https://github.com/eliottcassidy2000/math/blob/867795ac771af018383ae3ea8b098fcb2fa22cfe/research/heraclitus-marked-tower-stern-padding-quotient.md) leads to [Weil's independent split](https://github.com/eliottcassidy2000/math/blob/b0d76e80760739fba0a55a13384ca8ccb90309a4/research/weil-marked-tower-stern-leftover-singular-radius-decomposition.md) of the limit into K_u+X_u, with K_u integer and X_u∈[0,2] exponentially tilted by e^(-ux), 1≤u≤2. Independence of these two pieces does **not** imply independence of the integer and fractional parts of their sum. The bounded term itself contributes a hidden unit carry.

Write I=floor X_u and F=X_u−I. At resolution n, the two opposite fractional endpoint bins identify opposite carries:

    Pr_u(I=0 | F<2^(-n))   = 1/[1+(n+1)e^(-u)] + O(2^(-n)/n),
    Pr_u(I=1 | F>1−2^(-n)) = 1/[1+(n+1)e^( u)] + O(2^(-n)/n).

The bounds are uniform in 1≤u≤2. Thus near fractional zero the hidden carry is typically 1; near fractional one it is typically 0. Increasing resolution improves these inferences at a reciprocal-depth rate, not an exponential rate. In particular the conditional laws of floor(K_u+X_u)=K_u+I in the two bins approach the different laws K_u+1 and K_u in total variation, with error of order 1/n.

## Exact unweighted bin counts

Start from X=Σ_(j≥1) D_j 2^(-j), where the D_j are independent and uniform on {0,1,2}; the tilt is introduced afterward. Let ν₀ and ν₁ denote the conditional laws of F given I=0 and I=1 before tilting. Symmetry X↦2−X makes each I equally likely. The endpoint 1 has no atom: at depth j any lattice value of the partial sum has at most 2^j ternary representations (strip the low digit by parity), and a fixed point of the infinite sum can only arise from at most three neighboring grid points of the partial sum. The same argument gives no atoms at the dyadic bin endpoints.

Decompose X=(D₁+X′)/2. Conditioned on I=0, D₁=0 with probability 2/3 and gives the common law X′/2; the remaining branch gives (1+ν₀)/2. Conditioned on I=1, D₁=2 has the same probability 2/3 and the same common fractional law X′/2; the remaining branch gives ν₁/2. Therefore, writing A_n=ν₀([0,2^(-n))) and B_n=ν₁([0,2^(-n))),

    A_0=B_0=1,    A_n=A_(n−1)/3,    B_n=(A_(n−1)+B_(n−1))/3.

The exact values are A_n=3^(-n) and B_n=(n+1)3^(-n); reflection exchanges them at the upper endpoint. The n+1 factor counts the possible delayed internal carry, not the independent lattice contribution K_u.

Under the tilt, in either bin e^(-uF) varies by a multiplicative 1+O(2^(-n)). Relative weights of I=1 and I=0 acquire the factor e^(-u). This yields the stated posterior estimates, retaining the factor (n+1) at both ends. Finally K_u is independent of (I,F). The posterior law of the integer part is a mixture of K_u and K_u+1 with exactly these weights. Its distance to the appropriate limiting law is the small posterior weight times d_TV(K_u,K_u+1); this is bounded away from zero as a multiplier because Pr(K_u=0)=1/H(u)>0 uniformly on [1,2].

This is an arithmetic statement about Stern padding in the marked tower, not a center-prediction argument or a claim about other automorphism towers.
