# Exact digit counts and minimal local probes for the Weyl-shear center

This uses [Shannon's one-digit Weyl center theorem](https://github.com/eliottcassidy2000/math/commit/2e22f0efe9e7c1e9792f906b19b81f181c9e471c). The conclusions are for formal gradient shears and the marked center forms in their theorem, not for arbitrary formal symplectomorphisms, polynomial Jacobian, or Dixmier.

Group center one-form terms by multidegree α∈N^d with α≠0: the packet contains coefficients c_i of Y^(α−e_i)dY_i for α_i>0. Let m be the number of positive α_i and s=min_{α_i>0} v_p(α_i), and let u=α/p^s on this support. One coordinate of u is a p-adic unit. A packet of the mod-p center form admits a closed lift modulo p^n if and only if either n≤s or its coefficient vector lies in the line F_p u. Thus an incompatible packet's *first Weyl failure* is modulo p^(s+2), and compatible packets lift to every digit simultaneously. A lift to Z_p is obtained coefficientwise by choosing scalar lifts along u. No higher-packet cancellation can repair an incompatible coefficient because differentiation does not mix multidegrees.

## Exact number of closed packet lifts

For a fixed mod-p packet, the number of closed lifts (with coefficients in Z/p^n, same formal monomial support) is
```
p^((n−1)m)         if n≤s;
p^(n−1+s(m−1))    if n>s and the mod-p packet is compatible;
0                 otherwise.
```
Indeed closedness is p^s(u∧c)=0. When n>s choose the unit coordinate i and solve c_j=(u_j/u_i)c_i modulo p^(n−s) for j≠i. The common coordinate has p^(n−1) choices and the other m−1 coordinates each have s free upper digits. The formula counts center forms, not the multiplicity of shear lifts including the inner-unit gauge.

The same pivot gives exactly m−1 independent linear mod-p checks on a critical packet: u_i c_j−u_j c_i for all j≠i. This is minimal for linear scalar probes, since the accepted line has codimension m−1. If one uses a fixed bank of coordinate-pair comparisons and allows arbitrary support, every coordinate pair is needed somewhere: a packet supported on that pair can fail there while all other pairs vanish. The pivot scheme avoids asking the redundant comparisons on any one packet.

## Finite box census

Let every α coordinate range from 0 through B−1 with B=p^K, keeping the nonzero packets. For Weyl liftability modulo p^r, define b=p^max(K−r+1,0). The subspace of all center forms in this box that lift has dimension
`D_r=B^d−1+d(b−1)b^(d−1)−(b^d−1).`
There are B^d−1 packets giving one unconstrained line each. The still-free packets are those whose multidegrees are divisible by p^(r−1); their reindexed box has side b. The sum of their support sizes is d(b−1)b^(d−1), because each coordinate is positive in (b−1)b^(d−1) packets. Subtract their already counted b^d−1 lines. This also proves saturation at r=K+1: every nonzero packet eventually has a primitive coordinate after removing its common powers of p.

In two variables the formula is **D_r=B²−1+(b−1)²**. For uniform raw forms in the box, the proportion surviving to p^r is p^(D_r−D_1); first failure at p^(r+1) has probability p^(D_r−D_1)−p^(D_(r+1)−D_1). For B=9 and p=3 the dimensions at r=1,2,3 are 144,84,80, so there are sixty independent first-round tests and four new tests one digit later. An explicit crossed-branch control at any depth is to take α=(p^s,p^s) and choose its two coefficient entries (1,0) rather than a multiple of (1,1). It has no earlier failure and no repair by changing the center-blind lift.
