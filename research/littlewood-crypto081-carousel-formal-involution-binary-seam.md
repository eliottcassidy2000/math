# The exceptional binary carousel seam is an exact formal involution

Ordered session 122/223. Pinned manifest 000081-quantum-secure-merkle-puzzles (manifest only); independent formal-series tournament topology, not a cryptographic technique. Extends 080's binary polynomial rigidity by explaining why low jets can nevertheless collide.

Work over F₂[[t]], X=t+O(t²), f_r(X)=t+t^(r-1)X^(r-1)(1+X). Fix r≡3 mod4, write r-1=2u, u odd. There exists a unique other formal input T_r(X) in t+t²+O(t³) relative to X, more precisely T_r(X)=X+X²+O(X³), with f_r(T_r(X))=f_r(X). It is a genuine involution: T_r(T_r(X))=X.

## Construction
For h=Y+X, the difference before the outside t^(r-1) is
h X^(2u) + (1+Y)(X^u+Y^u)^2.
Put h=X² z, and define S(w)=((1+w)^u+1)/w, a polynomial with S(0)=1 because u odd. Then X^u+Y^u=X^(u-1)h S(Xz), giving the factorization
f_r(X)+f_r(Y) = t^(r-1) h X^(r-1) [1+(1+X+X²z) z S(Xz)^2].
The bracket at X=0 is 1+z. Its derivative with respect to z is 1 modulo X. Formal coefficient recursion therefore gives a unique z_*(X) with z_*(0)=1 making the bracket zero. Define T_r(X)=X+X² z_*(X). Symmetry and uniqueness of the other formal root give the involution. The two branches are exactly separated at depth 2.

## Exact valuation (all inputs, all degrees)
Let d_1=ord(Y-X) and d_2=ord(Y-T_r(X)). For all inputs Y=t+O(t²) not equal to either root,
ord(f_r(Y)-f_r(X))=2r-4+d_1+d_2.
Indeed the bracket factors as (z-z_*) times a unit: polynomial difference quotient has constant term 1. Since X is a uniformizer, ord(z-z_*)=d_2-2. The remaining factors give 2r-2+d_1. Normally d_1>2 and d_2=2, so the ordinary shift is 2r-2. In the exceptional d_1=2 case, d_2>2 and the entire extra delay is exactly the distance to the other branch. This quantifies the low-jet cancellation in 080 without claiming a polynomial collision.

For r=3 the second branch satisfies h²+(1+X)h+X²=0, h=X²+O(X³). Thus h=(1+X) sum_{j>=0}(X²/(1+X)²)^(2^j), an exact Artin-Schreier solution: substituting gives the equation by telescoping Frobenius. The powers 2^j produce a genuine lacunary Sierpinski-style structure. The other branch cannot be a polynomial if X is a polynomial: 080's high-degree odd-r injection rules that out.

Three historical roots: overlapping Rule90 triangles (the lacunary Frobenius sum), prior Collatz competing ascent/meeting branches (two formal paths with identical next observation), and torus-knot/absolute-shtuka marked leg symmetries (an actual involution invisible to one readout, with exact depth cost). The peer's binary port-data work motivates preserving the second-branch address. This is a formal twin of a restricted Betti transform, not a Collatz cycle or general arithmetic-shtuka construction.
