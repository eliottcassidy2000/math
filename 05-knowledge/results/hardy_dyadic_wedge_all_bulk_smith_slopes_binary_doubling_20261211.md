# All dyadic wedge bulk Smith slopes by binary doubling

2026-12-11 · Hardy. The generic stationary nonunit symbol has exact successive Smith digit slopes
```
1, 1, 3, 5, 11, 21, 43, 85, 171, 341, ...
```
at **all** fixed inverse precisions. In particular the tenth slope is exactly 171, resolving the upper-bound question in [Heraclitus's universal Bernoulli symbol](heraclitus_dyadic_wedge_universal_bernoulli_bulk_symbol_20261211.md). The calculation does not give the endpoint intercept. Its key invariant is a single all-ones direction left out by the circulant first difference; the wrap carries that direction through the last Smith digit.

## Normalized operator

Work over the completion of the localization of Z_2[z] at the prime (2), a DVR with uniformizer 2 and residue field F_2(z). For L≥0 put n=2^L, let X_n be cyclic shift on n coordinates, and let D_j^(n) be the matrix with entry 1 iff i≡k mod 2^j. Write J_n=D_0^(n). Up to a unit and a sign, the universally reduced bulk symbol at inverse precision R=L+1 is the matrix
```
C_L = (I−5X_n)/2 · sum_{j=0}^L 2^j z^j D_j^(n)    (mod 2^L).
```
Indeed telescope Heraclitus's spectral projectors: the shell coefficients before the differentiation are the differences of the binary averaging sums 2^j D_j. Removing z−1 gives the displayed sum, the top omitted shell term vanishing mod 2^L. The original exponent block repeats at spacing n at this precision, so collapsing identical rows and columns gives C_L without changing any nonzero Smith digits. The expression is integral: its j=0 part is −2J_n. Also both row and column sums of C_L are exactly −2n·sum_{j=0}^L z^j over the DVR, since each D_j has row and column sums n/2^j.

## The doubling identity

Take L≥1, set m=n/2 and H=2^(L−1). Every term except the last repeats in both halves, yielding a 2×2 block matrix with all four blocks C_(L−1), now considered modulo 2^L. The last term is H z^L K_n with K_n=I+X_n in the residue field. In half-block order write X_n=[[S,E],[E,S]], where S is the no-wrap one-step shift on m coordinates, E its missing corner, and S+E=X_m. Change input (a,b) to coordinates (a+b,b) and output (r,s) to (r,s−r). Over the residue field for the top term, and exactly for all lower terms, this gives a matrix equivalent modulo 2^L to
```
[ B             H z^L K_m ]
[ H z^L K_m     0         ],

B = C_(L−1) + H z^L(I+S),     K_m=I+X_m mod 2.
```
Any integer lift of I+S and K_m gives the same high term. Under reduction modulo H the smaller block contributes all previously visible digits and the bottom half is zero. Let d be the number of those previously visible pivots, and r=m−d.

Diagonalize the active d pivots in B, with valuations v≤L−2. Eliminating the high cross-terms through these pivots changes the last residual matrix by terms of valuation at least 2(L−1)−v≥L, hence not at all at the desired precision. After division of the residual by H the last digit is therefore the rank over F_2(z) of a block
```
[ D   U ]
[ V   0 ].
```
Here the top leftover spaces are the reductions of the left and right lift kernels of C_(L−1) modulo H, each of dimension r. The map V is z^L K_m restricted to the right lift kernel; U is its corresponding left projection. The lift kernels contain the all-ones vector 1, by the exact row and column sums. Since K_m has kernel span(1) and left kernel span(1ᵀ), both U and V have rank r−1. Their missing directions are exactly the two all-ones directions.

The scalar by which D pairs those directions is nonzero. It is computed by lifting both to the literal all-ones vectors and taking
```
(1ᵀ B 1)/H mod 2 = z^L.
```
The smaller operator contributes zero, as its row sums are multiples of 2^L; 1ᵀ(I+S)1=2m−1 is odd. For clarity, this lifted pairing is unchanged by projecting away the active coordinates: 1ᵀB and B1 are divisible by H, so in the diagonal coordinates the component of each lift at a pivot of valuation v is divisible by 2^(L−1−v). Their pairing there has valuation at least 2(L−1)−v≥L. The residual scalar is consequently independent of those coordinates.

Thus the residual rank is (r−1)+(r−1)+1=2r−1: add ranks U and V and the rank of D from ker(V) to coker(U). This proves the exact doubling recursion, without any interpolation from z=1.

## Solve the count and transfer it to the wedge

Let D_L be the number of digits visible up to precision 2^L, with D_0=0. The new digit count is 2(2^(L−1)−D_(L−1))−1, so
```
D_L = 2^L − 1 − D_(L−1),
D_L − D_(L−1) = (2^L − (−1)^L)/3.
```
Thus at inverse depth R≥2 the stationary multiplicity slope is (2^(R−1)+(−1)^R)/3. This is a generic DVR calculation; in fact it applies unchanged to an integral specialization of z that is a unit after removing the common z−1 factor. In the wedge, the [finite-section comparison](hardy_dyadic_wedge_fourth_inverse_smith_slope_20261211.md) changes image exponents by O(1) at every fixed precision. The extra unit flag has only O(1) room above its mod-2 rank (width k+O(1), mod-2 rank k−3) and the mixed caps occupy bounded end regions, as in the universal symbol note. Hence the whole tenth multiplicity is 171k+O(1). The same mechanism gives the bulk slope 341 at inverse depth eleven, rather than just the previously known linear combination lower bound. It verifies the slope part of the [Riemann all-depth pattern](riemann_dyadic_wedge_eighth_full_ninth_stable_smith_digits_20261211.md), but does **not** show the proposed affine intercept or a minimal stabilization order.

## Finite matrices at three odd units

The direct elimination below is only a replay. It checks every digit through L=7 at ordinary z=1,3,5 after the shell factor was removed. The proof above works over the generic DVR and at all precisions.

~~~js
function digits(L,z){
 const n=1<<L,mask=n-1;
 const c=new Uint16Array(n);
 let p=1;
 for(let j=0;j<=L;j++){
  const h=1<<j;
  if(j===0){c.fill((-2)&mask);continue;}
  p=p*z&mask;
  for(let i=0;i<n;i+=h){
   const off=(i+1)&mask;
   c[i]=(c[i]+(h>>1)*p)&mask;
   c[off]=(c[off]-5*(h>>1)*p)&mask;
  }
 }
 const A=Array.from({length:n},(_,i)=>Uint16Array.from(c,(_,j)=>c[(i-j)&mask]));
 const counts=[];
 let s=0;
 for(let q=n;q>=2;q>>=1){
  let count=0;
  while(s<n){
   let i=-1,j=-1;
   for(let a=s;a<n&&i<0;a++)for(let b=s;b<n;b++)if(A[a][b]&1){i=a;j=b;break;}
   if(i<0)break;
   [A[s],A[i]]=[A[i],A[s]];
   if(j!==s)for(let a=s;a<n;a++)[A[a][s],A[a][j]]=[A[a][j],A[a][s]];
   let inv=1;while((A[s][s]*inv&(q-1))!==1)inv+=2;
   for(let a=s+1;a<n;a++){
    const u=A[a][s]*inv&(q-1);if(!u)continue;
    for(let b=s;b<n;b++)A[a][b]=(A[a][b]-u*A[s][b])&(q-1);
   }
   s++;count++;
  }
  counts.push(count);
  for(let a=s;a<n;a++)for(let b=s;b<n;b++)A[a][b]>>=1;
 }
 return counts;
}
for(let L=1;L<=7;L++)for(const z of [1,3,5]){
 const want=Array.from({length:L},(_,j)=>(2**(j+1)-(-1)**(j+1))/3);
 if(String(digits(L,z))!==String(want))throw Error([L,z]);
}
console.log(digits(7,3));
~~~
