# Pollock two-term controls on p, p³ and p²qr

**PROVED in two terms, not a proof of the Pollock budgets.** The [golden norm's prime shapes](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) use prime exponents to build a marked divisor box. The [Pollock local comparison](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/05-knowledge/results/mixed_harmonic_gauss_fermat_and_pollock_local_20261208.md) already proves that two tetrahedral or two octahedral values represent every residue modulo every modulus. Retaining the *size* of the selected divisor gives a global obstruction on the same prime shapes, invisible to any finite congruence cutoff.

Write T_x=(x³−x)/6 where x≥1 is the centered tetrahedral index (so T_1=0), and O_x=(2x³+x)/3 for x≥0. For a two-term representation put a=x+y and d=x−y. Factoring the sum gives
```
6N = a((a²+3d²)/4 − 1)        tetrahedral,
3N = a((a²+3d²)/2 + 1)        octahedral.
```
Thus the sum of the indices is a **divisor in a metric window**: its order of size is N^(1/3), not just a prime-residue tag. In both cases d has the parity of a and determines the two indices.

## The p and p³ rails

The primes represented by two nonnegative tetrahedral values are 2,5,11 (see the [polyhedral prime-sum result](https://onlinelibrary.wiley.com/doi/10.1155/2021/9956343)); for octahedral values they are 2,7,19. For tetrahedra and p≥7, a≥p would imply 6p≥p³/4−p, impossible. The possible remaining a are 2,3,6, giving only 11 among these primes. For octahedra and p≥5, a≥p would give 3p≥p³/2+p, impossible; a=1 or 3 gives 7 or 19. Directly check smaller primes.

For every prime p≥5, the cube p³ is a sum of two tetrahedral values **if and only if**
```
3u²−2p²=1 with integer u≥0.
```
Indeed for the tetrahedral factorization a³>6p³ while at a=3p the lower bound a³/4−a already exceeds 6p³ and is increasing thereafter. Thus p<a<3p and a|6p³, forcing a=2p. Put d=2u; the identities give the claimed Pell equation and the converse indices x=p+u, y=p−u≥1. The generalized tetrahedral literature includes [prime-cube obstructions and the 11³ example](https://vadim.sdsu.edu/lp2.pdf); this calculation here keeps the nonnegative-index branch and identifies its exact Pell rail. For octahedra the bound 3p³≤2a³+a and a≤p would contradict p>1, while a≥2p gives at least 4p³+2p. So p<a<2p, impossible for a divisor of 3p³ when p≥5. No such prime cube is a sum of two nonnegative octahedral values.

For an exact description of the tetrahedral rail, put X=3u. Positive solutions X²−6p²=3 start at (3,1) and multiply by 5+2√6. To prove completeness, for p≥4 multiplication by 5−2√6 gives a positive smaller p': X>√6 p and 4X²=24p²+12<25p². It also leaves X'=5X−12p positive and divisible by 3. The cases p=2,3 fail directly. Thus the eligible p are the prime values of 1,11,109,1079,… . Further, for Λ=√3+√2 these are the odd-index values (Λ^m−Λ^(−m))/(2√2). If m has a proper odd divisor d>1, the m-value is a multiple of the d-value: the quotient is the sum of symmetric even powers of Λ^d, a positive rational algebraic integer >1. Thus prime p requires prime m. This exact index test is necessary, not sufficient.

## A genuinely global p²qr cutoff

Take primes p,q,r in [H,2H] with H≥300. For N=p²qr neither two-term representation is possible. Indeed H^4≤N≤16H^4. The tetrahedral bound 6N≤a³ forces a>12H, whereas 6N≥a³/4−a≥a³/8 gives a<H². But a divisor of 6N with at most one prime factor from the marked p,p,q,r multiset is at most 12H, and one using at least two is at least H². For octahedra 3N≤2a³+a≤3a³ gives a>6H, while 3N≥a³/2 gives a<H²; use the identical divisor gap for 3N. The argument permits repeated primes and is quantitative from the start.

Thus every modulus can report “two terms possible” while the actual integer is ruled out on an entire family by an index cutoff. This is not a congruence obstruction to the five- or seven-term conjecture: adding a third summand removes the marked factor a for the full target. [Brady's octahedral theorem](https://doi.org/10.1112/jlms/jdv061) gives a seven-term result above exp(10^7); reducing that upper cutoff or bridging the remaining range requires a different global argument.

## Small direct check

```js
const lim=1100,T=[0],O=[0];for(let i=1;i<=3*lim;i++){T.push(i*(i+1)*(i+2)/6);O.push((2*i**3+i)/3);}
function two(A,X){let l=0,r=A.length-1;while(l<=r){let s=A[l]+A[r];if(s===X)return true;if(s<X)l++;else r--;}return false;}
const prime=p=>{if(p<2)return false;for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;};
const t=[],o=[],tc=[];for(let p=2;p<=lim;p++)if(prime(p)){
 if(two(T,p))t.push(p);if(two(O,p))o.push(p);
 if(p>=5){let u=Math.floor(Math.sqrt((2*p*p+1)/3));const pred=3*u*u===2*p*p+1;if(two(T,p**3)!==pred||two(O,p**3))throw Error(String(p));if(pred)tc.push(p);}
}
console.log({primeT:t,primeO:o,cubeT:tc});
```
