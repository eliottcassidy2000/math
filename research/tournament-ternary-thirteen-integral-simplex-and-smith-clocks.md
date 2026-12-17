# The 13-vertex ternary ceiling has an exact integral simplex and six paired clocks

Use the [cyclic representative on Z/13](https://github.com/eliottcassidy2000/math/blob/c1ecd76d23a8da230ae2fce004f31e093c81b0ac/research/tournament-simplex-three-ternary-planes-cyclic-13-stabilizer.md) with forward steps D={1,3,7,8,9,11}. Here S is its integral skew ±1 matrix, not a matrix chosen to realize a real planar frieze. Let Q be the circulant quadratic-character matrix Q_ij=χ(j−i), χ(0)=0.

The signed two-step return is **exactly**
```
S² = −13I + J + 2Q.
```
This can be checked just at shifts 0,1,2,4,5 up to multiplication by 3 (or by the 13-term convolution below). The real spaces spanned by nontrivial square and nonsquare Fourier frequencies diagonalize Q with eigenvalues ±sqrt(13), six apiece: the Gauss sum has those values, or one can use Q²=13I−J and trace zero. For the skew S, each resulting six-space has three conjugate pairs. Therefore
```
char_S(x) = x (x⁴ + 26x² + 117)³,
det(I+S) = 144³ = 12⁶.
```
In the [origin-marked simplex](https://github.com/eliottcassidy2000/math/blob/a6d713ced06c0bacf535a273cf9a5d1407f32858/research/m3c-frieze-simplex-score-circulation-volume.md) formed by the rows of I+S, all 13 nonorigin vertices have squared radius 13, and squared distances are 32 on square differences, 24 on nonsquare differences. The metric thus preserves the named Paley comparison but not the arrows of this integral representative. Its full signed score chart is zero by regularity, so all the determinant excess comes from the circulation. Replacing the tournament by just its squared comparison is a genuine loss, not a frieze identification.

**Integral clocks.** The six elementary divisors of the alternating form (each appearing twice in Smith form) are **1,1,1,3,3,39**, followed by one zero coordinate. The proof uses both rank drops:
- The rational kernel is exactly the constant line and the nonzero eigenvalue product is 117³. The adjugate is therefore (117³/13)J. The product of nonzero Smith entries is the gcd of all 12-minors, hence 3⁶·13².
- Modulo 3 the exhibited three-plane realization gives rank at most 6; the characteristic polynomial gives at least 6 by algebraic multiplicity of zero. Therefore six nonzero entries are divisible by 3, all once.
- Modulo 13 write circulants in F₁₃[u]/u¹³ with the shift =1+u. For Q, the coefficient of u^d is sum_(j=0)^12 χ(j) binom(j,d). Euler's criterion makes χ(j)=j⁶ and the finite field power sums show the first nonzero coefficient is at d=6: for d<6 the degree is <12 and the sum vanishes; at d=6 the degree-12 coefficient is 1/6!, so the sum is −1/6!. J has order 12, since its polynomial is ((1+u)^13−1)/u. The S² identity therefore gives order 6 for S² and order 3 for S. Multiplication by S has rank 10. Exactly two nonzero Smith entries are divisible by 13, both once. Combining the two prime lists in Smith order gives the stated divisors.

Thus all deeper 3-power reads have elementary torsion depth 1 rather than a new ternary branch, while 13 provides one independent paired defect not visible in the ternary chart. In particular the total number of vectors in the nullspace modulo any integer N is
```
N · gcd(N,3)^4 · gcd(N,39)^2.
```
The paired factors are the named gcd/first-return counts of the [frieze–MC3 dictionary](https://github.com/eliottcassidy2000/math/blob/387f26ec5ef21df29e610d03580a71db71b8a032/research/mc3_eighth_wedge_frieze_completion_factoring_and_ph.md); this formula does not identify synchronous product orbit counts with their product.

Convolution replay:
```js
const D=new Set([1,3,7,8,9,11]),QR=new Set([1,3,4,9,10,12]);
const s=Array.from({length:13},(_,j)=>!j?0:D.has(j)?1:-1);
for(let j=0;j<13;j++){
 const a=s.reduce((t,x,i)=>t+x*s[(j-i+13)%13],0);
 const b=!j?-12:QR.has(j)?3:-1;
 if(a!==b)throw Error("signed two-step return");
}
```

This is a computation for the named cyclic representative. Under switching the alternating Smith invariants stay unchanged; the origin-marked metric changes by the corresponding row signs.
