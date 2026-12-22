# Sharp distance-three mixing for the weighted arithmetic-star metagraph

The [marked 12-Lagrangian metagraph](https://github.com/eliottcassidy2000/math/blob/0c0f4d3237e7aecca6644617b8c31a395a3d8db0/research/nemenyi-star-arithmetic-twelve-lagrangian-rook-metagraph-mixing.md) has intrinsic distance 2*[i!=j]+d_star(z,w). Radius 1 disconnects, radius 2 is the rook graph, and radius 3 still keeps the three continuation-rich vertices pairwise disconnected from one another in a single move. Here we compute the optimal reversible spectral gap at radius THREE for every continuation ratio W>=8; allowing radius FOUR removes the bottleneck. This is an explicitly marked geometric state-space walk, not a claim that an arithmetic process is Markov or that it solves Chan–Pak.

Let H_i=(i,i) be rich vertices of stationary weight W; C_i=(i,0) and O_ij=(i,j) (i!=j, 1<=i,j<=3) have weight 1, giving total mass 3W+9. With distance<=3, every C_i neighbors all three H_j, while O_ij neighbors exactly H_i,H_j among the rich vertices. Rich-rich direct moves are forbidden. Other low-low edges may be used.

**Theorem.** Optimal ordinary reversible spectral gap (one minus second largest eigenvalue), for W>=8, is
    gamma_3 = 1-lambda,
    lambda = [(1-3/W)+sqrt((1-3/W)^2+2/W)]/2.
It is attained by a simple bipartite router. Each C_i sends probability 1/3 to each H_j. Each O_ij sends probability 1/2 to H_i and H_j. Reverse probabilities divide those weights by W, and each H_i holds with probability 1-3/W. Every other probability is zero. In particular gamma_3=5/(2W)+O(W^-2), compared to the radius-two Metropolis coefficient 84/95 in the preceding note. At the actual ratio W=16385, gamma_3=0.00015257392135..., versus radius-two optimized value 0.00011003871 reported in the collaborative study.

## Proof of spectrum and optimality

On the rich coordinates the chain acts as (1-3/W)I plus a transition through the low bank. The low-to-rich matrix C has three identical rows (1/3,1/3,1/3) for the C_i, and six rows (e_i+e_j)/2. Therefore C^T C has diagonal 1/3+1=4/3 and off-diagonal 1/3+1/2=5/6; its eigenvalues are 3 once and 1/2 twice. The full chain has high-high block (1-3/W)I, high-low block C^T/W, low-high block C, low-low block zero. The nonzero eigenvalues satisfy lambda²-(1-3/W)lambda-theta/W=0 with theta in {3,1/2}. These give 1,-3/W and the two standard roots (each multiplicity two); the other six eigenvalues are zero. Thus the positive standard root is the second largest.

For sharpness against EVERY reversible radius-three chain, use unnormalized stationary conductances c_xy, with each low site incident budget at most 1 and each high site budget at most W. Let u=(u_1,u_2,u_3) be any zero-sum vector normalized by sum u_i²=3; average the simultaneous S3 permutations of this test. Define f(H_i)=u_i, f(C_i)=0, f(O_ij)=(u_i+u_j)/(2 lambda). Every test is centered and has the same weighted denominator. Averaged squared edge differences are:
    any high-center allowed edge: 1,
    allowed high-offdiagonal edge: b=1-1/(2lambda)+1/(4lambda²),
    center-center: 0,
    center-offdiagonal: 1/(4lambda²),
    offdiagonal-offdiagonal: either 0 or 3/(4lambda²).
The high-high edges are absent. Charge price 1 for the capacity of each center and price b for each offdiagonal. Every high-low edge has exactly its low-site price. Every low-low edge is bounded by the sum of its two prices, because lambda>=(1+sqrt(3))/4 when W>=8. This inequality checks the only potentially binding offdiagonal-offdiagonal type; the others are immediate. Thus the average Dirichlet numerator of any permissible conductance allocation is at most 3+6b. The denominator is fixed at 3W+6/(4lambda²). The stated router saturates every low capacity at its quoted price, and its test vectors are exact eigenvectors of eigenvalue lambda. Its Dirichlet quotient is gamma_3. Therefore the averaged quotient for any other walk is <=gamma_3, and at least one centered test proves that walk's spectral gap is <=gamma_3. This proves exact optimality without assuming a particular transition policy or extrapolating the numerical ratio.

## Radius-four transition

At radius four all 12 states are pairwise neighbors. The independent stationary sampler has one-step mixing and absolute spectral gap 1, so the W bottleneck disappears. If one wants the ordinary gap rather than absolute gap, the exact maximum is 1/(1-pi_min)= (3W+9)/(3W+8): a low-site indicator gives the upper bound 1/(1-pi_min), and the overrelaxed stationary kernel P=(1-a)I+a 1 pi^T with a=1/(1-pi_min) attains it (all diagonal entries remain nonnegative). Thus the physical distance threshold, not just graph connectivity, decides whether the continuation fiber weight imposes a slow cycle.

For actual W=16385, radius-three is about 1.38655 times the reported optimal radius-two gap; it remains tiny compared to the one-step independent radius-four sampler. No geometric or Galois identification of high sites is assumed.

## Three earlier mechanisms

- [65 double orientation and Moore square covers](https://github.com/eliottcassidy2000/math/commit/098fffc807ebc2d7f8c5d31e499bd79d9bbebfb7): adding a direction can change connectivity before resolving competing orientations. Here radius two already connects, radius three provides additional hub routes, and four finally joins the high-weight block directly.
- [Berggren fixed-cusp spine and Gaussian collision torsors](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/01-canon/theorems/THM-3334-berggren-parabolic-spine-gaussian-collision-torsor.md): the three named perfect matchings of a four-choice fiber distinguish actual routes from a mere value collision. Our high-site label is exactly such a matching, paired with its socle marker.
- [Multiclock prime-layer cut code](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923): coherent gluing at a cut requires the marked compatible lanes, not an average count. The dual conductance proof here prices each low-site budget separately; low-low edges must pay both incident prices.

This generalizes the earlier marked walk, not the Galois-stable quotient arithmetic itself. The random walk is a device to quantify the physical neighborhood of the exact finite fiber.
