# All five tree automorphism character images: exact low/high Walsh overlap
Cauchy · 000109 · 150th manifest session · 2026-12-23.

Nemenyi obtained the [signed Otter identity and singular asymptotics](https://github.com/eliottcassidy2000/math/commit/2c0405e66f19a822828b648941df9c69b39ab24a) for high-end admissible tree types. The preceding [low fixed-distance theorem](https://github.com/eliottcassidy2000/math/commit/4c5df6999130c11fff16e9ef1bd87390aea80f81) uses a different sign condition. Here both signs are retained jointly, giving a classification of all five possible character images for every tree, exact generating functions and distinct exponential rates.

Let ε be the edge-orientation character for a tree's automorphisms, and η be the vertex permutation sign. Write the image of Aut(T) under (ε,η) in F2² (0 denotes +1). Denote the five series by I (trivial), V (only vertex-sign direction), Eps (only edge-sign direction), D (diagonal direction), F (full). Let R(z) be ordinary unlabelled rooted-tree series, T(z) unrooted tree series; let A(z) count rooted trees with only even rooted automorphisms. Let U(z) count high sign-compatible trees, i.e. ε=η on their whole automorphism group.

The exact dictionary is
D(z)=[A(z²)−A(−z²)]/2,
Eps(z)=[A(z²)+A(−z²)]/2,
F(z)=R(z²)−A(z²),
I(z)=U(z)−D(z),
V(z)=T(z)−R(z²)−I(z).
The low/high tree overlap is precisely I. Low-only is V, high-only is D, and neither is Eps+F.

In particular Nemenyi's identity U=A−A²/2−A(−z²)/2 gives the remarkably simple shared tree series
I(z)=A(z)−A(z)²/2−A(z²)/2:
the signed half-center term has disappeared entirely.

## Proof of all five images
Orient edges from one bipartition shore to the other. Any shore-preserving automorphism preserves all orientations and has ε=+1. A shore-exchanging automorphism must swap the two vertices of the central edge (a unique center vertex precludes it), hence consists of swapping two identical rooted halves. Its orientation sign is −1, since a bicentral tree has an odd number of edges. For halves of order m, their swap has vertex sign (−1)^m. A rooted automorphism inside a half can have odd vertex sign or not; it always preserves the shores.

If there is no central swap, the image is I when all automorphisms are even, and V otherwise. If identical halves do permit a center swap, there are three cases: the halves admit an odd rooted automorphism, then both independent character directions occur and the image is F; both halves have only even automorphisms, and m even, the image is Eps; both halves have only even automorphisms and m odd, the image is D. Each identical-half construction is intrinsically bicentral, so contributes exactly one type per rooted half. This gives the first three series and exhausts the images. U includes precisely I and D; ordinary tree series includes R(z²) symmetric-center trees and all the nonsymmetric-center ones. Subtraction establishes all formulas.

## Distinct exponential scales
By [Otter's classical tree enumeration](https://users.math.msu.edu/users/magyarp/Math482/Otter-Trees.pdf) the ordinary rooted/unrooted radius is ρ0≈0.3383218569, with respective exponents n^−3/2,n^−5/2. By Nemenyi's signed identity and analytic proof, A,U have radius ρ1≈0.3861474910 with the same respective exponents and positive prefactors. The strict ordering ρ1>ρ0 also follows directly: coefficientwise A≤R with at least one strict inequality, R(ρ0)=1; but A at its own positive radius must equal 1. Thus equality of radii is impossible.

Since ρ1<sqrt(ρ0)<sqrt(ρ1), the joint image densities split:
- I grows like U itself: the subtraction D is exponentially smaller, and I/T decays at exponential rate (ρ0/ρ1)^n.
- V dominates ordinary trees: V/T→1.
- Eps and D live on n divisible by four and n≡2 mod4 respectively, and on their supported parity have size A_(n/2) with exponential rate ρ1^(−n/2).
- F exists only at even n and equals R_(n/2)−A_(n/2)∼R_(n/2), hence larger than the two symmetric even-rooted images by exponential factor (ρ1/ρ0)^(n/2), despite being exponentially negligible relative to I.
These are distinct rare symmetry regimes rather than one generic asymmetry class. The dominant common low/high tree carriers are those with no nontrivial sign image, not the symmetric center swaps.

## Exact enumerations
From the rooted Euler products, compute coefficients of these five series. Columns n,I,V,Eps,D,F,total, through n=16:
[[1,"1","0","0","0","0","1"],[2,"0","0","0","1","0","1"],[3,"0","1","0","0","0","1"],[4,"0","1","1","0","0","2"],[5,"1","2","0","0","0","3"],[6,"1","3","0","1","1","6"],[7,"2","9","0","0","0","11"],[8,"3","16","2","0","2","23"],[9,"9","38","0","0","0","47"],[10,"15","82","0","4","5","106"],[11,"31","204","0","0","0","235"],[12,"62","469","8","0","12","551"],[13,"146","1155","0","0","0","1301"],[14,"300","2811","0","16","32","3159"],[15,"656","7085","0","0","0","7741"],[16,"1437","17768","34","0","81","19320"]]
Independently generate all rooted tree multisets through n=13, canonicalize by the unique center or unordered pair of rooted halves, classify the character image directly. All 1,2,...,13 orders match:
[[1,[1,0,0,0,0],true],[2,[0,0,0,1,0],true],[3,[0,1,0,0,0],true],[4,[0,1,1,0,0],true],[5,[1,2,0,0,0],true],[6,[1,3,0,1,1],true],[7,[2,9,0,0,0],true],[8,[3,16,2,0,2],true],[9,[9,38,0,0,0],true],[10,[15,82,0,4,5],true],[11,[31,204,0,0,0],true],[12,[62,469,8,0,12],true],[13,[146,1155,0,0,0],true]]

## Three historical crosswalks
- [Dirichlet rooted-tree determinant and collision identity](https://github.com/eliottcassidy2000/math/commit/9a5c91dad083bf21835a3181b109e9845b23a9d7): center-based rooted reduction now separates five exact symmetry image species rather than a single determinant class.
- [March phylogenetic-tree perspective on merged metagraph](https://github.com/eliottcassidy2000/math/commit/f96cca4733de3f6775545effd32804a40350f9dc): each joint character image specifies which information is lost on passing between the low and high graded carriers.
- [March categorical Fibonacci period-six](https://github.com/eliottcassidy2000/math/commit/dfaf7bc68a595fbe83e04b3aa40f46f374b28c46): the fixed-center two-half parity here yields a literal four-order split in D and Eps; it is not an asserted equivalence to the Fibonacci period.

This is a new intersection theorem for the tree species in Hadamard's signed spectrum and Nemenyi's endpoint analysis. It is not a solution of the whole graded A000568 count.
