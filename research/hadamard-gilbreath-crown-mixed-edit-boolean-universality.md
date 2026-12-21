# A zero rectangle in the anonymous crown supports arbitrary integral gluing

Single mixed-to-mixed edits can create a new primitive direction beside the strict crown's torsion. Here is a simultaneous version. For K>=3 and m>=3, put C=floor(K/2)+1 and q=1+floor((K−C−1)/3). There is a *fixed q-by-q all-zero rectangle* in strict anonymous support in which one may insert any Boolean matrix B. The resulting integer matrix is integrally equivalent to the old nonzero Smith block **direct-summed with B**, plus zero padding. For a Boolean B this uses only genuine 0→1 edits and never changes the existing cokernel torsion; it can add exactly the new presentation represented by B. The split is integral, including at primes already dividing the old factor.

Use three of the colors and set all further inventory entries to zero. Identify a length-K inventory vector with its homogeneous monomial in x,y,z. A coefficient vector has zero marginal in all three colors if the polynomial vanishes whenever any two variables are set equal to 1. Hence every homogeneous multiple of
     
    V=(x−y)(y−z)(z−x)
    
is a zero-marginal trade. Its six coefficients are ±1 on the permutations of exponents (0,1,2). For each i=0,3,6,...<=K−C−1, take the trade
     
    x^i y^(K−C−1−i) z^(C−2) V
    
and mark its coordinate corresponding to (x,y,z) exponents (i+1,K−C−1−i,C). The coefficient there is ±1, and different trades have disjoint ranges [i,i+2] of the x exponent. Scale each trade by its sign. The marked coordinate evaluation E then sends these trades to the standard basis of Z^q.

Any two marked inventories have z-counts summing to 2C>K; their entire rectangle was zero in strict support by the Hall test. Let S be that support matrix, viewed as a bilinear form, and let T be the span of the q trades. All trades lie in the right and left kernels of S because their marginals vanish. The integral equality E|_T=I splits the ambient lattice as ker(E) direct sum T. The inserted rectangle is the form E^T B E, which vanishes on ker(E) and restricts to B on T. Thus in this integral decomposition the new form is diag(S restricted to ker(E), B). The old form was diag(S restricted to ker(E), 0_q); no old nonzero Smith data were lost. Using two disjoint copies of this construction gives rectangular insertion if the desired numbers of marked rows and columns differ.

This is an exact universality statement for finite edits of the anonymous support matrix. It is not a claim that arbitrary edited rectangles arise from actual prime paths.

## Sharp quadratic rectangle in the strict high-color chamber

The disjoint-support construction can be improved by using triangular, rather than disjoint, trades. Put H=floor(K/2)+1. At **every** level C from H through K, use all i=0,...,K−C−1 in the construction above, and mark the same target (i+1,K−C−1−i,C). Order marked coordinates lexicographically by increasing (z-exponent,x-exponent). Each trade has no term with z exponent greater than C; among its terms of z exponent C, the other one has x exponent i, below the marked i+1. Thus the marked evaluation matrix is unitriangular after sign-normalization, and integral back substitution gives the same exact block split.

There are q=sum_(C=H)^K (K−C)=binomial(K−H+1,2) such marks in the three-color face. This is sharp within that face's high-color chamber: at each fixed z-exponent C the K−C+1 coefficients of a zero-marginal trade must sum to zero, leaving at most K−C independent coordinate values. Our top-z triangular construction attains the sum of these capacities simultaneously. At K=8 this already accepts an arbitrary 6-by-6 Boolean block while retaining the original factor 44.
