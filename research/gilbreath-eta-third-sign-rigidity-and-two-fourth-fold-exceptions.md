# Eta-square preserves strict comparisons through the third fold, but not the fourth

Let E(p)=(p²−1)/24 and D be adjacent absolute differencing. For consecutive primes all >3 and below 2⁶⁴, every **strict** signed comparison between two neighboring D² cells survives eta-square reindexing. On a D² tie, the eta comparison depends on the three prime gaps d,e,f:
- flat (d=e=f): still a tie;
- increasing or decreasing arithmetic progression of gaps: increase;
- symmetric trough (d=f>e): increase;
- symmetric peak (d=f<e): decrease.

In particular, a transformed depth-three cell is zero exactly when the four primes are an arithmetic progression. At the next depth, there are **exactly two failures of strict comparison preservation through 2⁶⁴**, both among the smallest cones:
```
primes                original D³(right)−D³(left)    eta D³(right)−D³(left)
17,19,23,29,31                      2                          0
19,23,29,31,37                     −2                          2
```
The second is a genuine reversal, not just a tie. These statements are finite-range results, not a leading-wall proof.

## Third fold

Write the primes as p,q,r,s with successive gaps d,e,f. Put a=|e−d| and b=|f−e|. For nonzero differences let ε=sgn(e−d), η=sgn(f−e), and take +1 on a tie. The [strict adjacent gap comparison](https://github.com/eliottcassidy2000/math/blob/65b19fe9f76dd06fcfaf9edb0ebf624edbe4a183/research/eta-prime-square-preserved-gap-order-through-64-bit.md), together with the positive eta curvature on its ties, gives
```
24 [D²E(right)−D²E(left)] =
  2q(b−a) + 2e b + η(e²+f²) − ε(d²+e²).
```
The last three terms have absolute sum ≤6G² when gaps are at most G. If a≠b then |a−b|≥2, and q>3G²/2 suffices. When a=b>0, the last three terms reduce to 6e a on either monotone arithmetic progression of gaps, or to +2d(d+e) on a trough and −2d(d+e) on a peak. The flat case is exact. The [published gap search](https://primegap-list-project.github.io/fully-analyzed/) covers 2⁶⁴ with G=1550 as used in the adjacent-gap proof. The following exact sieve handles the smaller q (256,973 cones).

```js
const G=1550,T=3*G*G/2,N=T+2*G+20;
const mark=new Uint8Array(N+1),P=[];
for(let n=2;n<=N;n++)if(!mark[n]){if(n>=5)P.push(n);if(n*n<=N)for(let k=n*n;k<=N;k+=n)mark[k]=1;}
let count={up:0,down:0,peak:0,trough:0,flat:0,strict:0}, first={}, failures=[], max=0;
for(let i=1;i+2<P.length&&P[i]<=T;i++){const [p,q,r,s]=P.slice(i-1,i+3),d=q-p,e=r-q,f=s-r, a=Math.abs(e-d),b=Math.abs(f-e);
let A=2*q*(e-d)+d*d+e*e,B=2*r*(f-e)+e*e+f*f,D=Math.abs(B)-Math.abs(A);
let key=a!==b?"strict":!a?"flat":d!==f?(e>d?"up":"down"):(e>d?"peak":"trough");
count[key]++;first[key]??=[p,q,r,s,D];
let expected=key==="strict"?Math.sign(b-a):key==="peak"?-1:key==="flat"?0:1;
if(Math.sign(D)!==expected)failures.push({p,q,r,s,d,e,f,a,b,A,B,D,key});
if(a!==b){max=Math.max(max,Math.abs(D-2*q*(b-a))/(2*q*Math.abs(b-a)));}
}
console.log({T,N,count,first,failures:failures.slice(0,20),max});
if(failures.length||Object.values(count).reduce((a,b)=>a+b,0)!==256973)throw Error("third fold");
```

## Fourth fold

Keep the common five-prime span R and the sum H of the endpoints. The [two-sided curvature estimate](https://github.com/eliottcassidy2000/math/blob/71bea0b8785305b07ba84812db43db627c803293/research/gilbreath-eta-square-pascal-disjoint-mass-decoder.md) applied separately to both depth-three parents gives error ≤3R²/4 per parent in 24-scaled eta units relative to H times its ordinary value. The same common H works on the subwindows: their interval masses are each bounded by R²/4 on the full marked window. For a strict original comparison the main term has magnitude ≥2H; the error in the comparison is ≤3R²/2. With R≤4G and H≥2P for start prime P, P>6G² suffices. Below that threshold, an integer sieve evaluates both comparisons exactly using (right−left)(right+left) in the first transformed row; subsequent calculations never square the full prime. There are exactly 935,319 tested cones.

```js
const G=1550,T=6*G*G,N=T+4*G+20, M=new Uint8Array(N+1);let arr=[],bad=[],tested=0;
function s3(g,h,j){return Math.abs(Math.abs(j-h)-Math.abs(h-g));}
for(let p=2;p<=N;p++) if(!M[p]){
 if(p*p<=N)for(let k=p*p;k<=N;k+=p)M[k]=1;
 if(p<5)continue;arr.push(p);if(arr.length<5)continue;
 const [a,b,c,d,e]=arr;arr.shift();if(a>T)break;tested++;
 let x=s3(c-b,d-c,e-d)-s3(b-a,c-b,d-c);
 let u=(b-a)*(a+b),v=(c-b)*(b+c),w=(d-c)*(c+d),z=(e-d)*(d+e);
 let y=s3(v,w,z)-s3(u,v,w);
 if(x&&Math.sign(x)!==Math.sign(y))bad.push([a,b,c,d,e,x,y]);}
console.log({G,T,tested,bad});
if(tested!==935319||JSON.stringify(bad)!=="[[17,19,23,29,31,2,0],[19,23,29,31,37,-2,48]]")throw Error("fourth fold");
```
