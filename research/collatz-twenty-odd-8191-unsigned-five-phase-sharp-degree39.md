# An unsigned 8191 read recovers the five-phase Collatz clock

On the four [named marked rays of the 29-step repair](https://github.com/eliottcassidy2000/math/blob/b1a5b462b3e101831f4e6f45ea4c896444c6f104/research/collatz-twenty-odd-full-marked-pell-reflection-and-near-wall-fresh-sieve.md), the unsigned seed mod 8191 determines the index mod 5 relative to a specified ray. Moreover **one common polynomial of degree 39** compresses its 195 possible unsigned states to five values. One calibration on those values recovers the second digit of the chord root across all four listed orientations. This extends the [signed-point read](https://github.com/eliottcassidy2000/math/blob/12814ba81209aae40648a0b569d79d4db3c6051a/research/ramanujan-collatz-29-word-five-phase-visibility-two-primes.md). Degree 39 is sharp among nonconstant polynomials in the seed that are constant within each mod-5 phase; this is not a lower bound for arbitrary lookups.

Write X²−DY²=N and set p=8191. In split coordinates the point is (z,N/z), with z=z₀g^j and g of order 195. Here D splits, N is a nonsquare, and −1 is also a nonsquare. Equality of X² at two stride indices can only come from an overall sign, interchange, or negative interchange. The first two require respectively −1 or N/z₀² in H=⟨g⟩, both impossible. The **negative interchange** is possible in principle: its criterion is −N/z₀²∈H. But it fails on all four named rays. The two occurring start coordinates are 6246 and 3255, with g=6773 in the smaller square-root chart. Each unsigned orbit has exactly 195 states.

For a compressed read, define P₀(t)=2, P₁(t)=t and Pₖ₊₁(t)=tPₖ(t)−NPₖ₋₁(t). Then P₃₉(2X)=z³⁹+(N/z)³⁹, and its square is a polynomial of degree 39 in X². Since g³⁹ has order five, only five values occur. The same interchange criterion applies in the projected group: the preimage of ⟨g³⁹⟩ under raising to 39 is exactly H. This proves that all five values are distinct on each named ray. The seed determines X² by an invertible affine formula over F₈₁₉₁. Across the listed ray representatives the common calibration is:
```
P₃₉(2X)²    7682   1300   5343   3794   5472
c/5 mod 25    19      4      9      9      4
```
Changing the overall sign of the Pell point conjugates the signed chord-root calibration by multiplication by −1; the polynomial itself retains no overall sign.

For minimality, a polynomial in X² of degree d<39 gives a Laurent polynomial in z with even exponents between −2d and 2d. They are all distinct mod 195. On z₀g^j the only modes allowed by constancy on j mod 5 have exponent divisible by 39. None of the nonzero even exponents in the stated range are divisible by 39, so the observer would have to be constant. Equivalently, use uniqueness of discrete Fourier coefficients on the cyclic group of order 195; the leading exponent of any nonconstant input polynomial has nonzero coefficient.

This is a conditional local phase read. In the abstract split residue space the negative-interchange condition holds on 2 of the 42 cosets of H: [z₀]²=[−N] has exactly two solutions because −N is a square and the quotient is cyclic of even order. That local census does not show that a different genuine integer ray realizes either folded coset.

```js
const D=20945872230n,N=4837154307850n,p=65537n,Q=294912n;
const mod=(a,m=p)=>(a%m+m)%m;
function mul([a,b],[c,d],m){return [mod(a*c+D*b*d,m),mod(a*d+b*c,m)];}
function pow(x,k,m){let z=[1n,0n];for(;k;k>>=1n,x=mul(x,x,m))if(k&1n)z=mul(z,x,m);return z;}
const inv=(x,m)=>pow([x,0n],m-2n,m)[0];
function floor(a,b){if(b<0n)return floor(-a,-b);return (a-mod(a,b))/b;}
function rep(z,T){
 const m=N/25n;let P=z,Q=m,U=0n,u=1n,V=1n,v=0n;
 for(let i=0;i<=T;i++){
   const a=floor(P+144726n+(Q<0n?1n:0n),Q);
   [U,u]=[u,a*u+U];[V,v]=[v,a*v+V];
   P=a*Q-P;Q=(D-P*P)/Q;
 }
 const x=5n*(m*u-z*v),y=5n*v;
 if(x*x-D*y*y!==N)throw Error("norm");
 return [x,y];
}
const R=rep(126217991262n,1395),T=rep(67268181052n,9931);
if(R.map(x=>x%Q).join()!=="211240,245109"||T.map(x=>x%Q).join()!=="172124,98073")throw Error("mark");

const pp=8191n,ep=[6805n,5661n],f=pow(ep,24576n,pp);
const ep5=[91n,6n],f5=pow(ep5,24576n,125n);
let root=1n;while(root*root%pp!==D%pp)root++;
const g=mod(f[0]+root*f[1],pp);
if(g!==6773n||pow([g,0n],195n,pp)[0]!==1n||
 [3n,5n,13n].some(q=>pow([g,0n],195n/q,pp)[0]===1n))throw Error('order');
const tab={7682:19n,1300:4n,5343:9n,3794:9n,5472:4n};
for(const [W,k] of [[R,494n],[T,24081n],[[R[0],-R[1]],24082n],[[T[0],-T[1]],495n]]){
 let w=mul(W,pow(ep,k,pp),pp),w5=mul(W,pow(ep5,k,125n),125n);
 const z=mod(w[0]+root*w[1],pp),flip=mod(-N*inv(z*z,pp),pp);
 if(![6246n,3255n].includes(z)||pow([flip,0n],195n,pp)[0]===1n)throw Error('named fold');
 const images=new Set();
 for(let j=0;j<195;j++){
  images.add(w[0]*w[0]%pp);
  let a=2n,b=2n*w[0]%pp;
  for(let i=2;i<=39;i++)[a,b]=[b,mod(2n*w[0]*b-N*a,pp)];
  if(tab[b*b%pp]!==w5[0]/5n*7n%25n)throw Error('calibration');
  w=mul(w,f,pp);w5=mul(w5,f5,125n);
 }
 if(images.size!==195)throw Error('unsigned collision');
}
```
