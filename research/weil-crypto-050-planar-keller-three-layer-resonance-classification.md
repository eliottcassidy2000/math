# Three nonlinear layers in planar Keller maps: all but two resonance rays are shears
Session 050. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000050-key-agreement-from-composable-keys/README.md) only; independent algebraic geometry. Continues our earlier two-layer theorem (not a claim to settle planar Jacobian conjecture).

**Theorem.** Let F=id+H+K+L be a normalized planar polynomial Keller map over C, with nonzero homogeneous pieces of degrees r+1<s+1<t+1 (r>=1). If the exponent triple (r,s,t) is NOT on one of the rays
(r,2r,3r),   (r,2r,4r),
then a linear conjugacy makes F a shear. Thus only two specific additive-resonance rays can contain a nonshear three-layer map. The known quadratic shear composition (degrees2,3,4) lies on the first ray. This extends the archive's two-degree and sum-free support results.

## Setup
For homogeneous components U,V, write C(U,V) for polarized determinant: det(DU+DV)−det DU−det DV. The trace equations occupy degrees r,s,t, self determinants 2r,2s,2t and cross determinants r+s,r+t,s+t. det DL=0 and C(K,L)=0 always (the two top degrees are isolated). If L has trace0 then it is a homogeneous shear; in vertical shear coordinates L=(0,P(x)), C(U,L)={U_1,P}=−P'(x)∂_y U_1. Thus C(U,L)=0 makes U_1 depend only on x. If one shear layer has isolated cross determinants with both others, all first components depend only on x, hence F triangular. Its determinant is the product of two polynomial derivatives, so both are constant units with normalized value1; F is a shear.

The standard homogeneous dependency fact from prior work: two nonzero binary homogeneous forms f,g with zero bracket have f^deg(g) proportional to g^deg(f), by Euler and differentiation. Equal-degree components proportional; coprime degrees give powers of a single linear form. A homogeneous field with both determinant and trace zero is therefore a shear.

## Resonance list
If no trace degree is a sum of two positive trace degrees, the previous sum-free theorem applies (trace and determinant vanish separately and the planar Hessian-zero case gives shear). The only possible additive trace resonances are s=2r, t=2r, t=r+s, t=2s. Only collision among pair sums is r+t=2s.

- If s=2r but t neither 3r nor4r, L has isolated trace and determinant; its two cross determinants isolated (r+t=2s would force t=3r). Thus L is the all-cross shear.
- If t=2s and s!=2r, H trace/det isolated, and both its crosses isolated. H is the all-cross shear.
- If t=2r and r<s<2r, K has isolated trace/det and both crosses isolated unless 2s=r+t, i.e. (r,s,t)=(2a,3a,4a). This exceptional ray is resolved below.
- If t=r+s with s!=2r, H,K trace/det isolated, so both are homogeneous shears. Their cross cancels trace L. If parallel, the cross is zero and L has trace0; its cross constraints then force a common shear direction. If independent, choose H=(f(y),0), K=(0,g(x)). Both crosses with L are isolated, so L_2 depends only on y and L_1 only on x. The trace of L is a sum of pure powers while C(H,K)=−f'(y)g'(x) is a nonzero mixed monomial. They cannot cancel. This is impossible.
These cases exhaust all but rays (r,2r,3r), (r,2r,4r), (2a,3a,4a).

## Close the (2a,3a,4a) ray
Let d=2a+1,e=3a+1,f=4a+1, a>=1. Normalize L=(0,P) using det DL=0. Write H=(h1,h2), K=(k1,k2). Equations include
div H=div K=0, div L+det DH=0,
C(H,K)=0, {h1,P}+det DK=0, {k1,P}=0.
If k1=0, K is a vertical shear, whose isolated cross with H forces h1_y=0; det DK=0 then {h1,P}=0. If h1 nonzero, P_y=0, hence det DH=0 by div L=0, and h1 nonzero depending only on x is inconsistent with div H=0 and det DH=0 (det DH=−(h1_x)²). So h1=0, then div H and div L give common vertical shear.

Otherwise gcd(e,f)=1, so k1=b M^e,P=c M^f with nonzero b,c and M=αx+βy. If β≠0, change variables by linear conjugacy (x,y)->(x,M). Absorb the nonzero scale into constants. Then K=(b y^e,U x^e), L=(0,c y^f). The middle equation reads c f y^(f−1) h1_x −b U e² y^(e−1)x^(e−1)=0. Since f−e=a>0 and x,y independent, U=0 and h1_x=0. Divergence H gives h2 depending only on x; C(H,K)=0 gives h2_x=0, so H horizontal shear. Thus det DH=0 but div L=c f y^(f−1)≠0, contradiction.

If β=0, normalized K=(b x^e,−be x^(e−1)y+U x^e), L=(0,c x^f). Then det DK=−b² e² x^(2e−2). The middle equation forces h1_y=−b² e²/(cf) x^(d−1). Therefore h1=x^(d−1)(γx+ηy), η≠0. But div L=0 gives det DH=0, and div H=0, so H a homogeneous shear, whose nonzero first coordinate must be a pure power of one linear form. Contradiction (two different linear factors). Thus this ray also yields a shear.

No priority claim for the general Keller context; compare [Borisov planar frameworks](https://people.math.binghamton.edu/borisov/documents/papers/frameworks_v3.pdf) and our previous theorem. We have not solved the two residual rays or the unrestricted conjecture. The point is isolating exact algebraic collisions rather than treating three-layer cancellation as free.

Roots:
- https://github.com/eliottcassidy2000/math/blob/main/research/planar_keller_two_nonlinear_degree_layers_are_shears_20261214.md
- https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/planar_keller_three_line_frobenius_resonance_weil_20261210.md
- https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/planar_keller_frobenius_radial_interpolation_weil_20261210.md
