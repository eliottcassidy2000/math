# The six-slot threshold for affine Pollock charts and a mixed triangular fill

2026-12-11. A ternary quadratic chart cannot be obtained by affine substitution in only five positive-leading cubic slots. At six slots every such full-rank cancellation is three paired directions, and among the five Platonic cubics the only cross-family pairing is tetrahedral with dodecahedral. That exceptional pairing leaves a universal ternary triangular form. It gives an exact mixed seven-term representation for almost all targets and a mixed eight-term representation for every sufficiently large target. It does **not** prove [Pollock's original five-tetrahedral conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. Quantitative affine cancellation obstruction

Let L₁,…,L_s be the linear parts of affine index substitutions in r effective variables, absorbing each positive cube coefficient by its real cube root. Delete identically zero rows. The degree-three part is P(x)=Sum L_i(x)^3. If it vanishes identically, polarization gives
\[
 \sum_i L_i(x)L_i(y)L_i(z)=0 .
\]
For generic x all row values are nonzero. The rank-r image of the linear map y↦(L_i(y)) is totally isotropic for the diagonal nondegenerate bilinear form with diagonal L_i(x). In a real form of signature (p,q) a totally isotropic subspace has dimension at most min(p,q), by injectivity of either projection to a positive or negative coordinate space. Thus s≥2r, and if s=2r exactly r row values are positive for every generic x.

At equality, group the linear forms by proportionality. Cross one group's hyperplane at a point off all others (when r=1 there is just one group). Only that group's signs reverse, so it has equal counts of both signs. There must be at least r groups to have rank r, and each has size at least two. Thus there are exactly r groups, each a pair, in independent directions. The homogeneous cubes of independent directions are themselves independent, so each pair cancels identically, including its coefficient. For r=3 this proves **five impossible, six precisely three antipodal pairs after weights**.

The obstruction persists quantitatively for well-conditioned charts. Put the weighted 5×3 matrix in polar form U R with UᵀU=I. On the unit sphere of R³, each normalized nonzero row has uniform one-coordinate projection in [−1,1]. By the union bound choose a unit x for which |(Ux)_i|≥||u_i||/10 for every nonzero row u_i. One sign has at most two rows, so take a unit y annihilating them; zero rows are harmless. The remaining summands have one sign, and
\[
 \left|\sum_i (Ux)_i(Uy)_i^2\right|\ge \frac1{10}\sum_i |(Uy)_i|^3
             \ge \frac1{10\sqrt5},
\]
since ||Uy||₂=1. Polarizing P_U(x+y)+P_U(x−y)−2P_U(x) gives 6 times the left side, so the sup of |P_U| on the unit ball is at least 1/(30√5). The larger ball R(B) contains a ball of radius the smallest singular value s_min(R); thus the cubic for the actual chart has sup at least s_min³/(30√5). Its distance in sup norm to **any quadratic polynomial**, even after adding arbitrary lower-degree terms, is at least s_min³/(120√5). Indeed restrict to a diameter realizing that homogeneous sup and take the odd part of the residual at t=1 and t=1/2: subtract twice the latter to isolate 3/4 of the cubic coefficient. This excludes an approximate ternary quadratic chart with small residual unless one direction becomes ill-conditioned. It does not prohibit nonlinear index changes, Fourier methods, or a genuine cubic threefold argument.

## 2. Which families can pair over Q?

Over Q a cross-family pair has slope ratio determined by a ratio of leading coefficients being a rational cube. For the tetrahedral, ordinary cube, octahedral, icosahedral and dodecahedral cubics, the leading coefficients are
\[
 (1/6,\ 1,\ 2/3,\ 5/2,\ 9/2).
\]
Their (v₂,v₃,v₅) classes modulo 3 are respectively (2,2,0), (0,0,0), (1,2,0), (2,0,1), (2,2,0). Thus the only cross-family pair is tetrahedral–dodecahedral, ratio 27, with index slopes 3:−1. This is a one-dimensional reflected relation, not a conversion of one Platonic family into another. In a six-slot rank-three mixed chart any unpaired slot from the other three classes is a genuine obstruction.

For T(x)=(x³−x)/6 and D(y)=9y²(y−1)/2+y, let s=6m+1, and put b_s=T(3m+2)+D(m). Direct expansion gives
\[
 T(3m+2+3j)+D(m-j)=b_s+9s\,\triangle_j,\qquad
 \triangle_j=j(j+1)/2.
\]
This is the half-integer-centered pair along x+3y=s+1. Thus three mixed pairs at this scale contribute 3 b_s+9s R for **every** 0≤R<triangle_m, by Gauss's three-triangular-number theorem (Legendre applied to 8R+3). Each chosen j is less than m, so the lower D index stays positive and the T indices are at least 2. Note b_s=s³/24+O(s²) and 9s triangle_m=s³/8+O(s²).

## 3. One singleton gives a density-one chart; two give pointwise coverage

In particular the displayed chart, with three T and four D values, misses at most O(X^(2/3) log X) targets N≤X. With three T and five D values it covers **every sufficiently large** N, using two D singletons. Repetitions are permitted, as in Pollock's original convention; no claim of the smallest possible number of terms is made for this assignment.

Work in a window X≤N≤1.001X and choose h by X=(3/16)h³. Take s=p prime, p≡1 mod 6, in [h,1.01h]; choose each singleton index in [h/20,h/10]. Throughout the window (for X large), N−3b_p minus the one or two singleton values is between .04h³ and .08h³, while 9p triangle_m>.12h³. So the only remaining condition is divisibility by 9p. The D-singleton is x mod 9, so fixed residue classes take care of the factor 9. On one singleton the permitted indices in one such class have length ≫p, inject modulo p, and their cubic image has size ≫p. As in the [adaptive centre argument](pollock_adaptive_centers_20261203/README.md), the prime number theorem in the fixed progression supplies K≫h/log h primes. The count of successful prime probes on the fixed target progression has mean ≫K and variance O(K+K²h²/X), using the complete CRT period for each pair of primes and bounding its incomplete tail. Chebyshev bounds all misses in the window, and summing windows gives the asserted O(X^(2/3) log X).

For two singletons choose any prime in the same interval with p not dividing N. Such primes exist because at most O(1) primes of size comparable to h divide N≤O(h³). Modulo p, b_p=0: in its rational polynomial in p substitute p=0, m=−1/6, and use T(3/2)=5/16 and D(−1/6)=−5/16. So the odd-prime curve is D(u)+D(v)=N. It is **geometrically irreducible** for N nonzero mod p. In depressed coordinates D(w+1/3)=9w³/2−w/2. Any line factor of this plane cubic would be nonvertical and have v=αu+β. The cubic and quadratic coefficients force α³=−1 and β=0 after depressing, and the linear coefficient forces α=−1. That line requires zero target. The line at infinity is not a factor either, so absence of any line proves geometric irreducibility of the cubic.

Pick the singleton residue classes modulo 9 with u+v≡N−3b_p. Their reductions in F_p are arithmetic progressions of length ≫p inside the selected real intervals. On the normalization of the above cubic, any nonzero linear phase in u,v is nonconstant (otherwise the curve is in a line) and has pole divisor of degree at most three. For p>3 it cannot be Artin–Schreier modulo a constant. [Bombieri's complete curve bound](https://doi.org/10.2307/2373048) gives O(sqrt p) for each nonzero Fourier frequency, with an absolute constant (singular boundary points contribute O(1)). The zero coefficient is p+O(sqrt p) by Weil on the normalization. Completed progression indicators have Fourier l¹ norm O(p log p) in the unnormalized convention. Thus the count in the two intervals and chosen modulo-9 classes is ≫p+O(sqrt p log²p), positive for large p. This makes the target difference a positive multiple of 9p below the exact triangular budget. Fill by the three mixed pairs as above. All indices and the size bounds are actual positive integer indices; neither a singular fibre nor a relaxed real count is being used as a representation.

## Archive transfers

- [Older signed tournament/Collatz tetrahedral switch](https://github.com/eliottcassidy2000/math/commit/b09cb5faada9a8ed641dc4c61ee822098b9470c7): retain physical paired coordinates before taking a quotient. At the equality threshold the three pairing directions are actual and independent.
- [Hessian-nilpotence transport test](https://github.com/eliottcassidy2000/math/commit/13f7df1804596beeeccc6b9b7620001e72d411ee): polarize and inspect what happens to the whole form under substitution, rather than testing only a symmetric line.
- [October fixed Legendre section-group readout](https://github.com/eliottcassidy2000/math/commit/60ea42e66d7f57ded396dbb254f32b3d2776f7b3) and [the tiling annulus carrier](https://github.com/eliottcassidy2000/math/commit/51365a5386abbea4108b3a4e298849c2ac74ff54): keep arithmetic compatibility and the usable real window separate. A modular cubic root outside the actual interval is not an integer slot; the completed box estimate is what repairs this for two singletons.

The natural next step toward five tetrahedra is a genuinely nonlinear or rank-two-plus-arithmetic repair, not another full-rank affine three-square ansatz. The mixed eight chart does not bound the number of pure tetrahedral terms in an arbitrary mixed representation.

## Replay (Node JS)

```js
const T=x=>x*(x*x-1)/6,D=x=>9*x*x*(x-1)/2+x,Q=j=>j*(j+1)/2;
const assert=(x,s)=>{if(!x)throw Error(s);};
let pairs=0,curves=0;
for(let m=1;m<=230;m++){
 const p=6*m+1,F=T(3*m+2)+D(m);
 for(let j=0;j<m;j++){assert(T(3*m+2+3*j)+D(m-j)===F+9*p*Q(j),"pair");pairs++;}
}
const mod=(a,p)=>(a%p+p)%p;
for(const p of [7,13,19,31,37,43,61,73,97,103,109,127,139,151,157]){
 const m=(p-1)/6,F=T(3*m+2)+D(m);
 assert(mod(F,p)===0,"base");
 for(let n=1;n<p;n++){
  let S=0;for(let u=0;u<p;u++)for(let v=0;v<p;v++)S+=Number(!mod(D(u)+D(v)-n,p));
  assert(Math.abs(S-p)<=2*Math.sqrt(p)+3,"affine curve");
  curves++;
 }
}
const w=[[2,2,0],[0,0,0],[1,2,0],[2,0,1],[2,2,0]];
assert(w.map((x,i)=>w.map((y,j)=>i<j&&x.join()===y.join()).includes(true)).filter(Boolean).length===1,"cube class");
console.log({pairs,curves});
```
