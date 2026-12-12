# A paired separator gives full Smith gluing for extension-field banks with nonlinear profiles

2026-12-12. [Fermat's Frobenius test](https://github.com/eliottcassidy2000/math/commit/5e2ba68c6db925a9a4cade2b557f92923a78a734) detects when all relations are additive. [Lagrange's low-degree range](https://github.com/eliottcassidy2000/math/commit/7e281f3e4521166013f738f37e1d575a1076de4c) allows nonadditive relations but bounds their degree using the bank size alone. Pairing the geometric separators allows almost twice as many directions for a bank with no four collinear.

Let p be odd, q=p^f with f≥2, and take k distinct projective directions on F_q^d, d≥2. If 4≤k≤2p−1 and no four directions are collinear, the full gluing is
```
E=f(d−1), M=k(q−1), c=F_p-dimension of normalized relation profiles mod p.
(Z/p^E)^(M−k+1−2c) × (Z/p^(E−1))^(2c) × (Z/p^(E−f))^(k−1).
```
Trivial factors are omitted. The same formula applies more generally whenever every normalized relation mod p has functional degree at most p−2 on the F_p input vector space; additive relations are not required.

## The paired Frobenius separator

For 1≤n<q let w(n) be the base-p digit sum of n. The coefficients of ℓ^n, for ℓ with coefficient vector v, give evaluations on v of all products of monomials whose degrees in the successive Frobenius digits are n_a, with nonzero invertible multinomial scalars. Indeed ℓ^n=∏_a (ℓ^(p^a))^n_a and there are no coordinate-exponent carries: each n_a≤p−1. Therefore one may use any polynomial in v from this multihomogeneous collection to separate marked directions.

Fix a marked direction v. Partition the other points by their projective line through v; each part has at most two points. Pair across parts with at most one singleton. For k=4 this leaves a singleton even when one part has size two. Each pair is covered by a hyperplane missing v, as is each singleton. This gives t=ceil((k−1)/2) linear factors. Whenever w(n)≥t, assign them to t of the available digit slots, using the p^a-th power when assigned to slot a. Fill unused slots with linear factors nonzero at v. This is a separator in the allowed degree collection, so the ℓ_i^n have no relation for w(n)≥t.

Now interpolate normalized profiles by powers t^n. Each remaining exponent has functional degree w(n)≤t−1, since t↦t^(p^a) is linear over F_p. Hence the claimed range k≤2p−1 guarantees degree ≤p−2. This transfers the paired-line trick of the [prime-field conic calculation](https://github.com/eliottcassidy2000/math/commit/f71c1758e694c44c6a6e3891cad4d946ccbea1a3) to the full Frobenius degree inventory, not just to ordinary squares.

## Lifts and the three Smith slots

Induct on the modulus exponent j. At fixed j≥2, induct on the functional degree of a normalized relation's reduction mod p. Normalized translation differences remain relations and lower that degree. If the reduction has degree at most one, every normalized difference is divisible by p, and division by p and the modulus induction put it in the last digit. Sum along t=au for a∈F_p, choosing the input board translation with ℓ_i(h)=u. The last-digit difference profile has degree ≤p−2, hence zero sum on that line. The telescoping identity gives p f_i(u)=0 mod p^j for every u and i. Higher-degree reductions are impossible by the inner induction: all their differences reduce to zero, making the profiles additive. This proves that only last-digit normalized relations occur. The same argument is why functional degree, rather than ordinary one-variable degree, matters here.

Each normalized relation component has zero field sum. Products of two have functional degree at most 2p−4 < f(p−1), so they also sum to zero: in F_p coordinates a summed monomial must have every exponent a positive multiple of p−1 to survive. Thus the normalized relation pairing has rank zero, including for nonlinear profiles.

The marginal/synthesis argument of Fermat and Hardy now applies with the *full* normalized relation space. The marginal image has c independent first-digit constraints, because its annihilator is exactly the last-digit profile space. The synthesis kernel has k−1 independent constant modes of order p^f and c independent last-digit normalized modes. Their primitive directions are independent: the normalized modes vanish at zero while the constants do not. They lie in the mod-p marginal image, since constants pair to zero with normalized relations and the relation pairing is zero. Complete them to a basis there and lift; k−1 long slots shorten by f, c other long slots by one, and the initial marginal conditions already supplied c slots short by one. This proves the entire list.

## An F25 example where only the Hermitian test changes

Work in F25=F5[i], i²=2. In both banks keep the coordinate directions and add the rows of the symmetric matrix with diagonal a and off-diagonal 1. Let X use a=2+i, and Y use a=1+i. All 20 triples in each bank are independent. Both banks have ordinary square rank six; the Hermitian ranks are five and six. The primal witness for X is literal: its three added rows are pairwise Hermitian orthogonal and each has norm four, so their sum of norm profiles is four times the coordinate sum. Degree weights ≥3 are separated by the paired proof. The weight-two exponents are 2,6,10, and the only additional relation is the one-dimensional norm relation at 6 (defined over F5). The linear relation profiles contribute six F5 dimensions in both banks. Thus c=7 and 6 respectively, giving
```
X: 125 factors mod 625, 14 mod 125, 5 mod 25.
Y: 127 factors mod 625, 12 mod 125, 5 mod 25.
```
The integer factors here follow from the proof; the compact replay independently checks the finite-field ranks and uniform matroids, not a 15,625-point elimination. The result does not assert the same argument for the F9 norm example, where a nonlinear profile of degree two is already outside the p−2 line-sum bound. It is not an ordinal partition result.

## Replay
```js

const p=5,q=25,md=x=>(x%5+5)%5;
const add=(a,b)=>((a%5+b%5)%5)+5*((Math.floor(a/5)+Math.floor(b/5))%5);
const neg=a=>md(-a%5)+5*md(-Math.floor(a/5));
const mul=(a,b)=>{const x=a%5,y=a/5|0,u=b%5,v=b/5|0;return md(x*u+2*y*v)+5*md(x*v+y*u);};
const pow=(a,n)=>{let x=1;while(n){if(n&1)x=mul(x,a);a=mul(a,a);n>>=1;}return x;};
function rank(A) {
 A=A.map(r=>r.slice());let n=0;
 for(let j=0;j<A[0].length&&n<A.length;j++){
  const b=A.findIndex((r,i)=>i>=n&&r[j]);if(b<0)continue;
  [A[n],A[b]]=[A[b],A[n]];
  const iv=pow(A[n][j],23);
  for(let i=n+1;i<A.length;i++)if(A[i][j]){
   const d=mul(iv,A[i][j]);for(let t=j;t<A[i].length;t++)A[i][t]=add(A[i][t],neg(mul(d,A[n][t])));
  }
  n++;
 }
 return n;
}
const make=a=>[[1,0,0],[0,1,0],[0,0,1],[a,1,1],[1,a,1],[1,1,a]];
const X=make(7),Y=make(6);
function check(S){
 let arcs=0;
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++){
  if(rank([S[i],S[j],S[k]])!==3)throw Error("not arc");arcs++;
 }
 const O=rank(S.map(v=>v.flatMap((a,i)=>v.slice(i).map(b=>mul(a,b)))));
 const H=rank(S.map(v=>v.flatMap(a=>v.map(b=>mul(a,pow(b,5))))));
 return [arcs,O,H];
}
if(check(X).join()!=="20,6,5"||check(Y).join()!=="20,6,6")throw Error("rank");
console.log(check(X),check(Y));
```
