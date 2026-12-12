# The sharp clique-count threshold for reconstructing a multipartite book

2026-12-12. [Euler's five-part collision](https://github.com/eliottcassidy2000/math/commit/5276964eee8bc876ee80ca8a11ad4f5a1ebc6501) separates the largest book from the edge, triangle and degree observations in #1033 versus #600. The exact repair extends to every part count:

**Theorem.** For p>=4, the clique counts through size p−1, together with the maximum triangle degree sum, determine all p positive part sizes of a complete multipartite graph. This holds with ties and for positive real part weights. For the positive real-weight model the threshold is sharp: at every strictly ordered positive part vector, the clique counts through size p−2 and the maximum triangle degree sum leave a local family with varying largest book. For integer graphs the sufficiency is exact; the general real lower obstruction does not by itself produce integer collisions at every p. Euler's explicit five-part collision supplies the first nontrivial integer example.

## The monotone constant term

Let a_1<=...<=a_p be the part sizes and L_j=sum_(i<=j) a_i. The complete multipartite clique count of size j is the elementary symmetric polynomial e_j(a); in the weighted setting this means the same product sum. The maximum triangle degree sum is 3e_1−L_3, and the largest book is e_1−L_2.

Given e_1,...,e_(p−1), the part polynomial is P_c(X)=Q(X)+c with only its constant c unknown. **For any j between 1 and p−1, L_j is strictly monotone as c varies over any nontrivial interval where all roots remain real.** To see this first take distinct roots and implicitly differentiate:
```
d L_j / dc = - sum_(i<=j) 1/P_c'(a_i).
```
For x below a_(j+1), let f(x)=1/prod_(h>j)(x−a_h). Partial fractions, or simply the leading coefficient in the interpolation of f at a_1,...,a_j, give
```
sum_(i<=j) 1/P_c'(a_i) = f[a_1,...,a_j].
```
Now f(x)=(-1)^(p−j) prod_(h>j)(a_h−x)^(-1). Every derivative of the unsigned product is strictly positive on that interval, so the divided difference has strict sign (-1)^(p−j): subtract the interpolating polynomial and apply Rolle j−1 times to see that the leading coefficient is f^(j−1)(xi)/(j−1)! at some interior point (for j=1 use just f(a_1)). This proves a fixed nonzero sign for dL_j/dc.

There is no gap from repeated roots. If the common derivative Q' has a multiple root, any real-rooted P_c must vanish there, hence at most one c is allowed. Indeed for a real-rooted polynomial its derivative has a simple root between consecutive distinct roots, and multiplicity exactly one less at each repeated root; the total counts exhaust its degree. If Q' has simple critical points, real-rootedness of P_c is exactly the alternating weak sign conditions at those points. These cut out an interval in c, with simple roots in its interior whenever it has positive length. Continuity of the sorted roots and strict monotonicity on that interior give injectivity also at the endpoints.

Take j=3 to prove the claimed reconstruction. In particular one additional count, K4, really does repair Euler's first five-part collision; no K5 count is necessary. An alternative direct five-part check: with Euler's L,H,A,B,C notation and M=A+B, the clique count K4 is H[C+(H−L)A]+(M−H(H−L))A−A². Its derivative in A at a feasible point is B−A−H(H−L), always nonpositive. For high parts d<=e and low parts a,b,c<=d, the negative derivative is d²+de+e²−(d+e)(a+b+c)+ab+ac+bc, minimized at a=b=c=d where it is (e−d)². Therefore the quadratic is injective on feasible A. The constant-term argument gives a dimension-independent explanation.

## One fewer clique count cannot recover the weighted book

At strict order a_1<...<a_p, the gradients of e_1,...,e_(p−2) span exactly the vectors obtained by evaluating polynomials of degree at most p−3 on the a_i. This follows by differentiating elementary symmetric polynomials: the i-th coordinate of grad e_l is sum_(h=0)^(l−1) (-a_i)^h e_(l−1−h). Add the two step vectors grad L_2 and grad L_3. They are independent modulo that polynomial span. Indeed, suppose a polynomial G of degree at most p−3 plus a combination of the two step vectors vanishes on the coordinate list. Then G vanishes at a_4,...,a_p, so either G=0 or it is a nonzero multiple of prod_(i>=4)(X−a_i). The latter is strictly monotone to the left of a_4. The first and second coordinates would require G(a_1)=G(a_2) because the step values there agree, which is impossible. The remaining step coefficients are then also zero.

Thus (e_1,...,e_(p−2),L_3,L_2) is a locally invertible map of the p weights. Vary its last coordinate keeping all the preceding ones fixed. All weights remain strict and positive nearby, the degree score and reported clique counts stay fixed, and the largest book e_1−L_2 changes. Choosing the starting weights sufficiently close to balanced also puts these whole local families above the Mantel edge threshold. This real-weight argument is not an integrality claim.

## Small receipt

In Euler's exact five-part example the two K4 counts are 1672 and 1708; the extra count resolves that collision. At equal parts the initial polynomial may have a multiple derivative root, so one must use the singleton argument rather than insert zero denominators into the implicit derivative. Losing the order mark j by taking j=p also kills the new information: L_p=e_1 is already fixed.


## A uniform (not asserted sharp) stability bound

For two positive part lists with the same e_1,...,e_(p−1), set n=e_1 and let Delta be their absolute degree-score difference, which is exactly |Delta L_3|. On the intermediate real-rooted interval every root is monotone in the constant term on its own critical-point interval, hence remains between the corresponding positive endpoint roots and lies in [0,n]. In the divided-difference formula, each unsigned derivative term of order j−1 divided by (j−1)! is a product of p−1 inverse gap factors counting powers. Each denominator gap is at most n, and the number of weak compositions of j−1 into p−j factors is binom(p−2,j−1). Thus
```
|dL_j/dc| >= binom(p−2,j−1)/n^(p−1).
```
Integrate for j=3 and use continuity at repeated roots. The absolute constant-term change is at most n^(p−1) Delta/binom(p−2,2). To turn this into a direct book bound, let R be the p-th root of that upper bound. For every intermediate root x, the initial polynomial has absolute value at x at most the constant-term change, so x lies within R of at least one initial root by its product factorization. The labeled ordered root path is continuous. It therefore stays in the connected component of the union of those intervals of radius R that contains its initial root; that component has diameter at most 2pR. In particular the largest book changes by at most 4pR (sum the motions of the two smallest roots). This is a coarse uniform Holder estimate at degeneracies; it does not replace the sharper tripartite recovery theorem under its different fixed-count constraints.
