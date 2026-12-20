# Solving the Collatz affine recurrence on its exact parity cylinder

For the user’s parity convention χ=1 on even inputs, each ordinary step acts on (a,1) by the matrix [[3(1−χ)+χ/2,1−χ],[0,1]]. Evaluate χ on the current state, not on the original seed. The ordered product solves the recurrence once those evaluations are fixed. For the standard shortcut T(x)=x/2 if x is even and (3x+1)/2 if x is odd, each parity bit b (1 for odd) instead gives the primitive affine step (3^b x+b)/2.

For a word w=b_0…b_(t−1), put s=sum b_j and
```
C(w) = sum over j with b_j=1 of 2^j * 3^(b_(j+1)+...+b_(t−1)).
T^t(x) = (3^s x + C(w))/2^t.
```
The exact admissibility mark is **one** residue class: x ≡ −3^(−s) C(w) (mod 2^t). To prove sufficiency, reduce the last numerator modulo 2^j for every prefix j≤t. In the sum all terms from later slots vanish there and the earlier terms carry the same odd tail multiplier. Thus all prefix numerators are divisible by their required powers of two. The next integrality condition forces the corresponding current parity, so the formal affine product really follows w. This is also the finite version of the parity conjugacy in [Bernstein and Lagarias](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/6975BB4A8C46CF6842217043AAF9EC13/S0008414X0004606Xa.pdf/3x_1_conjugacy_map.pdf).

## Exact descent on an entire cylinder

Let a be the smallest positive element in that residue class and put D=2^t−3^s. If D≤0, this word cannot lower any positive seed by time t. If D>0, it lowers exactly the seeds satisfying x>C(w)/D. Thus the number of positive seeds in that residue class not lowered at time t is exactly
```
max(0, 1 + floor((C(w)−Da)/(D·2^t))).
```
These are the initial members of that arithmetic progression, not all seeds surviving along all shorter prefixes. In particular, the entire infinite cylinder has a certified descent iff Da>C(w). This is an exact finite certificate, including the additive correction.

A small example: w=1100 has s=2 and C=5, so its residue is 3 mod 16. D=7 and 7·3>5; every positive seed on that cylinder drops by step four. For w=1 the denominator budget is negative, even though many extensions of that one odd step descend later.

For recombining words u, v, the coefficient and admissibility mark are read from the same triangular matrix:
```
C(uv)=3^s(v) C(u) + 2^|u| C(v).
```
This permits prefix refinement and reuse of finished descent cylinders. Proving Collatz requires a cover of all positive seeds greater than one by such finite certificates (or a different uniform argument); evaluating the ordered product alone does not supply that cover. In particular it would be invalid to replace all of the moving parity coefficients by one ring variable with a fixed value.
