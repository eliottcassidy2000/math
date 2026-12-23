# 204 — Light-window threshold: exact list fibres and universal Moore read

2026-12-23. Mathematical transfer from [source 204](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000204-testable-codes-log-redundancy). Read intro, idea, construction and light.tex in full, including the two-sided balanced-product dimension argument, local-list cancellation, lift group, torus action and correction of sections. Other technical proofs still queued. No Lean build. The source uses K>=4D to identify window lists of size <=2D. We isolate that ONE uniqueness ingredient, not the entire LCC/LTC parameter dependence.

The earlier peer U0CRAM6B6PN obtained a complete Gram census of two-coordinate parity-list explanations. This is the full-window all-degree boundary, with an exact extra-read cost; the source's holonomy still requires separate matching and symmetry arguments.

## 1. Light list threshold

Let V=F2^n, 0<=K<n. A set A of labels has moment syndrome M_K(A)=(sum_{x in A} prod_{i in I} x_i)_{|I|<=K}. The empty set is allowed. Nonempty zero-syndrome sets have size >=2^(K+1), with equality precisely affine (K+1)-flats.

Proof (standard minimum-weight RM dual fact, elementary here): K=0 says nonempty even sets have >=2 points, with two points an affine line. For K>=1, restricting a zero-syndrome set to either side of an affine hyperplane gives degree-(K-1) zero syndrome, by multiplying a test by the affine indicator. Some hyperplane splits the set, since parity rules out a singleton; both nonempty sides contain >=2^K labels. At equality any hyperplane splits it equally or misses one side. In the affine span of the set every nonconstant linear functional splits it equally, hence the Fourier transform of its indicator vanishes at nontrivial frequencies. Therefore the set equals its affine span. The reverse direction follows by summing polynomials of degree <=K over a cube of dimension K+1.

Consequently lists of size <=W are unique if W<2^K; sharp for n>K. For source 204's local size <=2D this degree sufficient for just uniqueness is K>log2(2D), rather than linear in D. (The paper has other reasons for taking a much larger K.)

## 2. Complete equality fibre at W=2^K

Let K>=1, D=2^K, and |A|=D. No lower-weight list has its syndrome. Two distinct size-D explanations must be disjoint, with their union an affine (K+1)-flat, by section 1. The affine dimension a of A therefore completely prices the fibre:

    a=K:   all 2^(n-K) cosets of the direction of A;
    a=K+1: A and its complement inside its affine span;
    a>K+1: A alone.

For the first line, A itself is a K-flat, and every (K+1)-flat containing A consists of it and a parallel coset. All such cosets give the same syndrome. For the second line the containing flat must be the unique affine span. For the third line no containing flat exists. This includes all cases (a>=K by cardinality). No assertion that a partial pair-window Gram syndrome has this classification.

Write G(n,j) for the Gaussian binomial [n choose j]_2. Number of parallel-class fibres = G(n,K), each of size 2^(n-K). Number of nonflat double fibres =

  2^(n-K-1) G(n,K+1) ( C(2D,D) - 2(2D-1) ) / 2.

Indeed each (K+1)-flat has C(2D,D) half subsets, 2(2D-1) of which are K-flats. Each nonflat half spans that flat, and complementation pairs them without overlap. Number of singleton fibres = C(2^n,D) minus the total members of the first two classes. When n=K+1 both first and second type have size 2 but are distinct geometric strata.

64-label (six-bit) tiling bank examples:
K=1: 63 fibres of size32.
K=2: 651 fibres of size16, 312480 double fibres; no singletons.
K=3: 1395 fibres of size8, 16717680 double fibres and 4392718848 singletons.
K=4: 651 fibres of size4, 37868060664 double fibres and 488451200955648 singletons.
These are subset-of-label explanations, not counts of unlabeled tournaments.

## 3. Exact adaptive extra degree-(K+1) reads

Given the entire degree-K syndrome at distance D, the exact number of additional binary degree-(K+1) polynomial moment reads needed, in the worst case within that known fibre, is:
- 0 for singleton;
- 1 for nonflat pair;
- n-K for flat-coset class.

Lower bounds are counting. A degree-(K+1) squarefree coordinate monomial separates a pair because their difference is a (K+1)-flat and some K+1-coordinate chart is invertible on its direction. For a flat class, choose K coordinates I giving an isomorphism from the direction U to F2^K. Every coset has a unique representative with those coordinates zero. For each coordinate j outside I, read the moment of x_j prod_{i in I}x_i. Precisely one point in the coset has all I-coordinates one; its j-coordinate is the unknown zero-chart representative's j plus a known direction value. Thus n-K named monomials recover the coset. The known syndrome identifies the fibre type and direction, so choices may depend on the free initial syndrome.

## 4. Universal fixed bank: exterior algebra versus Moore determinant

If the extra checks must be fixed before the degree-K syndrome is seen, a bank of degree-(K+1) monomials must contain ALL C(n,K+1) such monomials. For any coordinate (K+1)-flat through zero, split into equal K-flats; only the corresponding coordinate monomial has nonzero moment difference. This is an exact missing-check witness.

For arbitrary F2-linear combinations of degree-(K+1) monomial checks there is a much smaller universal bank of at most n tests. Let k=K+1 and identify F2^n with F_(2^n). For a k-flat with basis directions v_1,...,v_k, the new degree-k moment vector is its Pluecker wedge v_1 wedge ... wedge v_k. Indeed expand each degree-k monomial in the k parameters: only the product of all k distinct parameters survives the sum, and its coefficient is precisely the determinant of the selected coordinate rows (signs equal in characteristic two). Translation leaves it unchanged.

Apply the linear map on the exterior power given by Moore determinant
    M(v_1,...,v_k) = det(v_j^(2^i))_{0<=i<k,1<=j<=k} in F_(2^n).
This map is alternating multilinear over F2 and nonzero for independent directions: a zero determinant yields a nonzero linearized polynomial of degree <=2^(k-1) with all 2^k elements of their F2-span as roots, contradiction. The n bits of M are fixed linear combinations of the new monomial checks, so they separate EVERY pair of threshold explanations. No field arithmetic means that physical reads were free: this statement permits arbitrary linear-combination checks, in contrast to named individual monomials.

Exact fixed linear-combination optimum for K=1 (k=2) is n for n>=3, and 1 for n=2. Proof: a separating linear map B: exterior^2 V -> F2^m gives an alternating bilinear map B(x,y) nonzero whenever x,y independent. For any nonzero x, it has kernel span(x), hence m>=n-1. If m=n-1 the maps B(x,-) are all surjective, and every nonzero output character gives a nondegenerate scalar alternating form on V. For odd n this is impossible. For even n>=4, the Pfaffian of a linear combination of the m coordinate alternating forms is a polynomial of degree n/2. On F2^m it must equal 1 away from zero and 0 at zero, which has unique squarefree polynomial degree m=n-1 (1+prod(1+a_i)). Since n/2<m this is impossible. The Moore construction gives the matching n. The same conclusion holds for k=n-2 by exterior duality (identification via a volume form sends decomposable vectors to decomposable vectors).

For general 2<=k<=n-2, restricting to k-2 fixed directions and using the preceding exact k=2 result gives m>=n-k+2; duality also gives m>=k+2. Thus max(n-k+2,k+2)<=m<=n, with the central case still open in this note. For k=n-1 and k=1 every vector is decomposable; m=n. For k=n there is only one possible wedge, so m=1.

The 64-label case K=1 needs 15? No: named monomials need C(6,2)=15; arbitrary fixed XOR combinations need 6; known-fibre adaptive needs 5. At K=2, named 20, adaptive max4, arbitrary fixed between5 and6. This is a literal version of the old named tournament arc versus arbitrary XOR measurement distinction.

## 5. Exact small replay

Enumerated every size-D subset for (n,K)=(3,1),(3,2),(4,2),(5,2),(4,3), 50748 subsets total. Histograms of fibre sizes:
    (3,1): {4:7}
    (3,2): {2:35}
    (4,2): {2:840,4:35}
    (5,2): {2:17360,8:155}
    (4,3): {2:6435}
Direct JS replay:
```js
function pop(x){let n=0;while(x){x&=x-1;n++}return n}
for(let [n,k] of [[3,1],[3,2],[4,2],[5,2],[4,3]]){
 let N=1<<n,D=1<<k,ms=Array.from({length:N},(_,i)=>i).filter(i=>pop(i)<=k);
 let v=Array.from({length:N},(_,x)=>ms.reduce((s,m,i)=>s|(((x&m)===m?1n:0n)<<BigInt(i)),0n));
 let fibers=new Map();
 function go(j,t,s){if(!t){fibers.set(s,(fibers.get(s)||0)+1);return}
 for(let i=j;i<=N-t;i++)go(i+1,t-1,s^v[i])}
 go(0,D,0n);
 let hist={};for(let z of fibers.values())hist[z]=(hist[z]||0)+1;
 console.log(n,k,hist)
}
```

## 6. Three historical roots
- [March tournament-as-code dictionary](https://github.com/eliottcassidy2000/math/blob/60a8c0fb4442bec0c048aa7cdc0eb58416b4a177/07-reflections/tournaments-as-codes.md), historical/heuristic with corrections: a labeled tournament is a binary orientation board; here the moments refer to a SET of boards, the equality syndrome and read hierarchy are exact for that specified carrier. A fixed-score affine tournament cube can use the same theorem on its latent coordinate labels.
- [November octonion holonomy tomography](https://github.com/eliottcassidy2000/math/blob/60a8c0fb4442bec0c048aa7cdc0eb58416b4a177/05-knowledge/results/session170_holonomy_homotopy_20261103/holonomy_code/NOTE.md): lower central depth is a Reed–Muller code, and affine-flat missed defects already matter. The new threshold quantifies the ambiguity of two half-defects and cost of extra checks.
- [Gilbreath OR-moment single-pulse obstruction](https://github.com/eliottcassidy2000/math/blob/60a8c0fb4442bec0c048aa7cdc0eb58416b4a177/research/euclid-gilbreath-or-moment-all-order-single-pulse-sharp-flat.md): the prime residue-adjacency constraint can select between moment completions. Our exact full-cube list inequality is independent of that constraint; actual prime-gap realizability and the distinguished left wall remain separate.

Next: can a physical prime or tournament window realize a structurally constrained subfamily of these boundary cosets, and what is the exact fixed XOR threshold for central exterior powers? No general testability, Chan–Pak, or Gilbreath conjecture is proved here.
