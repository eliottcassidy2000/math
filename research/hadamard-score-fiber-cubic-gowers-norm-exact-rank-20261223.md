# Exact Gowers U3 of the tournament cubic carry on every score fiber

Circular pass 48, directory 000210. Source intro defines Gowers norms and states a U4 inverse theorem. We derive an exact finite cubic example, not an inverse theorem or new general bound.

Let V be the binary cycle space of K_n (n>=3), so every fixed-score-parity fiber is an affine translate of V. Let e_j(x) denote the elementary symmetric Boolean polynomial in the edge bits. Put ℓ=e_1, q=e_2. Since e_1 e_2=e_3 over F_2, the cubic carry phase f(x)=(-1)^e_3(x) has cubic leading term ℓ q on every such fiber. Translation or adding any quadratic correction does not affect U3, and U4 is one.

The linear form ℓ on V is not zero (a triangle is odd). Let W=ker(ℓ|V), and B be the polar form of q. On W, B(u,v)=u·v since in all edge coordinates B(u,v)=u·v+ℓ(u)ℓ(v). Put R=rank(B|W). Then **exactly**
```
||f||_(U3)^8 = 1/8 + (7/8) 2^(-R).
```
Proof. Write V=F_2 e⊕W with ℓ(e)=1. The cubic third differential on a=(α,u), b=(β,v), c=(γ,w) is
```
T(a,b,c)=γ B(u,v)+α B(v,w)+β B(u,w).
```
All terms involving B(e,·) cancel in pairs. Averaging its sign over c leaves probability that T(a,b,·)=0. For α=β=0 this means B(u,v)=0, probability (1+2^-R)/2; for (α,β)=(1,0),(0,1),(1,1) respectively it means v, u, or u+v lies in the radical, automatically making B(u,v)=0, probability 2^-R in each case. Average these four cases.

## Exact all-size ranks
Let d=dim V=binom(n-1,2). The orthogonal complement of W is cut space plus the all-edge vector 1. Every possible radical vector is δA+λ1. Its boundary is n*1_A+|A|1+λ(n-1)1 over F_2, and its total edge sum is |A|(n-|A|)+λ binom(n,2). Enforce both vanish.
- n=1 mod4: cut must vanish; all-edge vector is an even cycle, radical dimension 1.
- n=3 mod4: cut must vanish; all-edge vector is odd, radical dimension 0.
- n=0 mod4: boundary requires λ=|A| mod2 and parity forces λ=0, giving even cuts, radical dimension n-2.
- n=2 mod4: λ=|A| mod2, parity automatic, radical dimension n-1.
Subtract these dimensions from dim W=d-1. This yields paired ranks n=3,4 ->0; 5,6 ->4; 7,8 ->14; 9,10 ->26; 11,12 ->44; etc. Thus the third-order norm is exactly 1 at 3,4; its eighth power is 23/128 at 5,6 and 16391/131072 at 7,8. In the growing-rank limit the eighth power tends to 1/8, not zero: three direction samples lying in ker ℓ give the persistent contribution. This is a cubic phase with a permanent named linear gate, not a random cubic.

This differs from the previously derived maximum correlation under affine corrections: that is a bias optimization, while U3 measures the entire third-derivative tensor and is invariant under even quadratic corrections. The rank above is the restriction to the even subspace, not the whole quadratic polar rank.

Archive: cubic pinch ribbon matching Gram (mixed loop survives), cubic-wheel moment threshold (order matters), cycle Gram primary Witt cancellation (named radical rather than determinant). Shannon's fixed-score second-carry rank and the intrinsic Fourier chart theorem are the direct antecedents; the formula here identifies the exact next derivative norm on the same named affine fibers.
