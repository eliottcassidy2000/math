# Fibonacci prime test and the golden quintic's additive ray coordinate

Let K=Q(zeta_5), u=phi^2, L=K(u^(1/5)), and E=Q(x) for a root of f=X^5−5X^3+5X−3. The companion f_7 and the order-20 affine group were constructed in the parent note.

## Call the arithmetic phase directly

For p != 5, the Frobenius multiplier is p^3 mod 5: the cyclotomic multiplier p is modified by (p/5)=p^2 mod 5. At p=-1 mod 5 the type is 1,2,2, and at p=±2 it is 1,4. If p=1 mod 5, Frobenius is a translation, so its type is 1^5 or 5. In this case put k=(p−1)/5. Complete splitting is equivalent to u^k=1 in F_p for either image of u, since all fifth roots of unity are present. Take either root phi of x²−x−1 modulo p. Its conjugate is −1/phi and k is even. The Binet identity gives (phi−phi')F_k=phi^k−phi^(−k), so the exact split test is

    p = 1 mod 5 and F_((p-1)/5) = 0 mod p.

Use fast doubling or memoized scalar pairs. Below 5000 the 668 unramified primes split into 29 fully split (first 211), 134 five-cycles, 163 double transpositions, and 342 order-four types. The checker compares the Fibonacci test to evaluating the quintic at every residue. This supplies the previous tournament code directly with arithmetic data.

Let theta_S and theta_1 weight split primes and the progression 1 mod 5 by log p. The signed prime input is exactly 5 theta_S − theta_1. Prime powers of exponent at least two contribute O(sqrt(X) log^2 X), so the previous sufficient GRH estimate is equivalent to bounding this one contrast by O_epsilon(X^(1/2+epsilon)). More sharply, with the Chebotarev class frequencies 1,4,5,10 out of 20 the average of the augmentation character at g^r is

    [5 divides r] + [2 divides r] + 2[4 divides r].

In particular, Chebotarev's prime number theorem gives square contribution sqrt(X)+o(sqrt(X)); higher exponents contribute O(X^(1/3) log^2 X) by the elementary count. The power-summed input is therefore 5 theta_S − theta_1 + sqrt(X) + o(sqrt(X)). This real square bias comes from the four-state table; the desired cancellation is not proved.

## Exact additive color on multiplicative prime generators

For D_5(X)=X^5−5X^3+5X, the four critical points have values ±2 twice each (write X=z+z^−1). The discriminant of f is 5^5(3²−4)²=5^7. Since f(X+3) is Eisenstein at 5, the shifted root over Q_5 is a uniformizer generating the local integer ring. Thus disc(E)=5^7, not just the discriminant of f. For f_7 the discriminant formula instead gives 3^4·5^7: its power basis has index 9. The augmentation representation has rational conductor 5^7 by the conductor-discriminant identity; under induction from the cyclic character over K the factor disc(K)=5³ gives relative conductor norm 5^4. Thus the Hecke conductor is (5) in K. Its Euler factor at rational 5 is 1, since inertia is transitive on the root set.

The Minkowski bound for K is below 2, hence its class number is one. Write t=zeta_5−1 in O_K/(5)=F_5[t]/(t^4). For a unit a in this finite ring divide by its scalar residue and expand log(a/a(0))=l_1 t+l_2 t²+l_3 t³. Then

    color(a) = l_1 + l_2 + l_3 mod 5.

This is a multiplicative-to-additive homomorphism by the nilpotent logarithm (denominators 2 and 3 are units). The vectors for zeta_5 and phi are (1,2,2) and (0,2,3) since phi=1+zeta_5+zeta_5^−1. Thus it kills both units. They generate 100 images: phi has scalar residue 3 of order 4, and zeta_5 and phi^4 are independent order-five elements distinguished by their linear terms. The whole unit group has order 500. Since L/K already supplies a quotient of order 5 of the ray class group, the image of global units has exactly 100 elements and is the entire kernel of the surjective color homomorphism. So L is the full ray class field of conductor (5), and the color of any principal ideal generator prime to 5 computes its Artin symbol up to selection of the generator of the cyclic group. This is an additive coordinate on the multiplicative input, not a new GRH assertion.

## Six sheets and cyclic word packets

Choose the complementary pentagon pair P fixed by the affine Galois group. For any of the five other pairs Q, the two two-edge intersections of sides of P and Q are matchings omitting the same vertex. With P containing 01,12,23,34,04 and Q containing 01,04,13,23,24, the matchings {12,34} and {13,24} omit 0. Rotation gives the five other pairs and the five different omitted vertices. This proves the permutation-equivariant identification of resolvent sheets with a fixed sheet plus the five roots. The associated étale algebra is Q × E; its zeta divided by zeta_Q squared gives the augmentation L-function including the factor at 5. The checker tests all 3600 labelled equivariance cases.

A separate three-state model names Zeckendorf-compatible blocks A=00,B=01,C=10. These are different from the Ferrers dispatch colors. The directed rule decrees only B→C forbidden at a seam, including the closing seam in a cyclic word. Its matrix is all ones with that single entry zero, with characteristic polynomial x(x²−3x+1). Thus trace(M^n)=phi^(2n)+phi^(−2n), giving 3,7,18,123,843 at lengths 1,2,3,5,7 respectively. At length 7 there are 840 nonconstant rooted words, hence 120 primitive cyclic packets. Both here and in the Frobenius stream the primitive orbit counts are recovered from the rooted trace of the permutation or transfer by the same divisor inversion. In this shift the dynamical zeta is 1/(1−3z+z²). The coding does not identify the shift with the arithmetic Euler product.

- [Milne, Class Field Theory](https://www.jmilne.org/math/CourseNotes/cft.html)
- [Dummit, Solving Solvable Quintics](https://site.uvm.edu/ddummit/files/2021/04/Solving_Solvable_Quintics__Math_Comp_57_no195_1991__pp_387_401.pdf)

Run node check_ray.js to check the finite claims.
