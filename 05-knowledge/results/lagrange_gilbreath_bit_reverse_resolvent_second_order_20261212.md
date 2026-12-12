# The bit-reversed Gilbreath height has a negative m log m correction

The [all-width two-rail chart](https://github.com/eliottcassidy2000/math/commit/3829f96fdc955675873d47b21b815c3a3573519d) gives the exact minimum height H_(2^m) for its strict comparison pattern. Its positive block resolvent sharpens the asymptotic to

    log_2 H_(2^m) = m^2/2 − m log_2(m) + O(m).

There is also an exact integral normal form: the right-neighbor pivot operator minus identity is similar over Z to **one** nilpotent shift of length 2^m, not just rationally or modulo odd primes. The result concerns this specific sign pattern, not arbitrary Gilbreath delays or actual prime gaps.

## The generating polynomial and integral shift

Use K_N, X_N and the right-end read ell_N from the two-rail proof. Write G_m(z)=ell_N (I−z K_N)^(-1) X_N, N=2^m, and put phi(z)=2z+z². The rail coordinates of X_N are (X_(N/2),(I+K_(N/2))X_(N/2)), and ell_N sums the two right-end reads. For L=K_(N/2), the inverse block numerator before dividing by I−phi(z)L is

    [ I−2zL   zI ]
    [ zL       I ].

Multiplying by the input rails and summing gives (2+z)I+L. Therefore the scalar exact recursion is

    G_0(z) = 1,
    G_m(z) = (2+z)G_(m−1)(phi(z))
             + (G_(m−1)(phi(z))−G_(m−1)(0))/phi(z).

All coefficients are nonnegative integers. In particular H_(2^m)=G_m(0). The degrees are 2^m−1 and the leading coefficient is 1, since the z times the composed polynomial contributes the unique top term. The block determinant, using a formal indeterminate T, is det(T²I−(2T+1)L)=T^N by induction. So K_N^N=0. The matrix of paired observations ell_N K_N^(i+j) X_N, 0<=i,j<N, has anti-diagonal 1 and zero beyond it, hence determinant ±1. Factoring it through the integer Krylov columns (X_N,K_N X_N,...,K_N^(N−1) X_N) shows those columns have determinant ±1. They give the claimed integral shift basis and remain a basis at every modular precision.

## The second-order growth law

The two-rail lower bound already gives log_2 H >= (m−1−b)(m−b)/2 for b=ceil(log_2 m). Expanding it yields m²/2−m log_2 m+O(m) as a lower bound. For the matching upper bound, positivity gives G_m(0)<=G_m(z) for z>0. In the recursion omit the negative subtraction to bound a step by the multiplier 2+z+1/phi(z). Take z=exp(m/2^m)−1. Since 1+phi(z)=(1+z)², the iterated arguments are z_j=exp(y_j)−1 with y_j=m 2^(j−m), for j=0,...,m−1.

If y_j<=1, the base-two log of the multiplier is at most −log_2 y_j+O(1), since exp(2y_j)−1>=2y_j. If y_j>1, that log is O(y_j), and those y_j sum to less than m. The sum of −log_2 y_j in the small range is m(m+1)/2−m log_2 m+O((log m)^2): summing over all j gives the quadratic and log terms exactly, and deleting the last O(log m) possibly negative terms costs O((log m)^2). The bounded errors add O(m). This means the unstructured optimum saves m log_2 m bits to second order compared with the simple multiplicative construction; it still cannot have polynomial height.

## Exact coefficient replay

This checks all constant terms against the independently inverted triangles through width 2048, and checks degree, monicity, and positivity.

```js
let G=[1n];
function plus(a,b){return Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n));}
function phiTimes(a) {return plus([0n,...a.map(x=>2n*x)],[0n,0n,...a]);}
function comp(a){let h=[];for(let i=a.length-1;i>=0;i--)h=plus(phiTimes(h),[a[i]]);return h;}
const match=[1n,2n,5n,16n,69n,430n,4137n,64436n,1676353n,74555322n,5777029421n,792086153688n];
for(let m=1;m<=11;m++){
  const C=comp(G), D=comp(G.slice(1));
  G=plus(plus(C.map(x=>2n*x),[0n,...C]),D);
  while(G.at(-1)===0n)G.pop();
  if(G[0]!==match[m]||G.length!==(1<<m)||G.at(-1)!==1n||G.some(x=>x<0n))throw Error(m);
  console.log(m,String(G[0]),G.length-1);
}
```
