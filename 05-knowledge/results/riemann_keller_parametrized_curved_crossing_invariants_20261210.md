# Complete parameter-preserving comparison of two curved crossings

December 10, 2026. The [leading unparameterized jet test](riemann_keller_unparameterized_first_jet_prime_power_20261210.md) isolates prime powers. One can compare two arbitrary non-straight graphs without straightening either one first, provided the parameter on the graph is preserved.

Let R=Z/p^k or Z_p, and let g(x),h(x)∈R[[x]] both be x+O(x²). There is a determinant-one formal map preserving the coordinate axes separately as sets and taking (x,g(x)) to (x,h(x)) with **the same x parameter** if and only if

    [x^(p^v−1)] g ≡ [x^(p^v−1)] h mod p

for all 3≤p^v and v≤k (all v in the p-adic case). This includes p=2. In particular, for the straight target h=x this gives sufficiency with the original parameter and not just order-by-order reparametrization. The theorem does not classify changes of parameter between two curved graphs.

## Reformulate as restriction of a relative closed form

Take independent mixed coordinates x,z=Y, write y=z+A, X=x+B. For a map of the stated type the linear part is the identity: preserving graph parameter gives the first factor 1, preserving axes makes the matrix diagonal, and determinant one makes the second factor 1. The perturbations therefore start in order two. The two axes are preserved if and only if A(x,0)=0 and B(0,z)=0. The graph condition is exactly

    A(x,h(x)) = g(x)−h(x),     B(x,h(x)) = 0.

Area preservation is A_z=B_x. Thus α=A dx+B dz is a closed one-form whose restrictions to the axes vanish. Its pullback to the graph z=h(x) has coefficient A(x,h)+h'(x)B(x,h). Requiring this sum to be g−h is sufficient: correct the normal component by adding the exact form

    d[x z(z−h(x)) Q(x)],      Q=−B(x,h(x))/(x h(x)).

The denominator causes no problem, since B(x,h(x)) has order at least two and h(x)/x is a unit. This form has zero pullback to both axes and to the graph, and along the graph its dz component is x h(x)Q. The two component conditions now hold. Inverting y=z+A constructs the required formal map.

## Exact image of relative closed forms on any graph h

The axis restriction excludes pure-axis terms in the appropriate differential slots. At mixed weight (i,j), i,j≥1, with i+j≥3, closure says ja=ib for the coefficients of x^(i−1) z^j dx and x^i z^(j−1) dz. Put r=min(v_p(i),v_p(j)). Over Z_p the general solution is a multiple of d(x^i z^j)/p^r. Over Z/p^k, when r<k, this remains true up to coefficient errors in p^(k−r); when r≥k there is no restriction on this weight.

Take a pure power N=p^v≥3, with v≤k in the finite ring. Only weights i+j≤N can contribute to [x^(N−1)] on the graph, and every such mixed weight has r≤v−1 because i,j are positive. The restriction of the primitive closed generator is the formal derivative of x^i h(x)^j divided by p^r. Its target coefficient is divisible by p, since differentiation contributes N and r≤v−1. The finite-ring coefficient error is already divisible by p, since k−r≥1. This proves that none of the forbidden coefficients can be produced, regardless of the higher coefficients of h.

Conversely, at weight N, the leading coefficient on the graph is the same as on the diagonal, since h(x)=x+O(x²). The radial calculation gives a unit ideal except for N=p^v with v≤k, where it gives exactly pR. Therefore build a form degree by degree with the prescribed pullback coefficient. Each preceding correction contributes a multiple of p at every later forbidden weight, by the previous paragraph, so it cannot spoil the only restrictions. This triangular procedure converges formally and determines the entire image. Taking the coefficient series to be g−h proves the test.

The invariants here are genuinely comparative: two graphs with nonzero and equal residues at the obstructed weights can be mapped to each other with fixed graph parameter, although neither can be mapped to the diagonal with that parameter.
