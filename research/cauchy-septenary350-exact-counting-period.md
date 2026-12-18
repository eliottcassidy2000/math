# The exact counting period of the two 350-row Fano carriers

The [common order-21 cone for the two carriers](https://github.com/eliottcassidy2000/math/blob/3c4e69d4b7284fae29dfb506de73359bc813812f/research/septenary350-two-carriers-exact-conductor-and-hilbert-basis.md) has conductor 23 for existence. Its cubic quasipolynomial for the **number** of banks has minimal period **28,706,496**, not merely a period dividing that integer. The exact periods by coefficient degree are
```
coefficient of d³   d²   d¹        d⁰
minimal period   1    2    624   28,706,496
```
In particular the top two terms of the count are
```
(2944525/107477121024)d³
+ (46265537/71651414016 + (−1)^d·95/2822144)d².
```
These specify the counting function for multisets with order-21 symmetry on the two named carriers, not the unrestricted scale-one problem.

## Bound the numerator before computing it

Keep the source's coordinates (d,h,y,c), with h≡y mod 2 and c≡5d−43h mod 8. The nine positive primitive ray degrees are 48, 62, 48, 13, 7, 64, 16, 106, 52, summing to 416. Write D(z)=∏(1−z^r) over these nine degrees. Triangulate the compact slice using its vertices and cone back to the origin. A simplicial cone and each face have a generating function whose denominator is the product for the rays it uses, and whose numerator is the lattice sum over the half-open fundamental parallelepiped. The numerator degree is smaller than the sum of the ray degrees in positive dimension. The zero face has series 1. Inclusion-exclusion over the closed simplicial cones therefore shows that multiplying the full generating function by D gives a polynomial of degree at most 416, even allowing a contribution from the zero face. So the counts through d=416 determine that entire polynomial exactly. Its actual degree is 396, with 263 nonzero coefficients.

## Read the minimal periods from exact poles

Divide that polynomial by each cyclotomic divisor of D until the remainder is nonzero. The surviving pole orders (root order : multiplicity) are
```
1:4, 2:3, 3:2, 4:2, 6:2, 7:1, 8:2, 12:2, 13:2, 16:2,
24:1, 26:1, 31:1, 32:1, 48:1, 52:1, 53:1, 62:1, 64:1, 106:1.
```
A pole of order e at a primitive r-th root contributes that root's exponential multiplied by a polynomial of degree e−1, with nonzero leading coefficient. Distinct exponential modes cannot cancel in the coefficient sequences. Here the top degree for r=1 is 3, for r=2 it is 2, and for the other double poles it is 1. Thus the period of the linear coefficient is the lcm of the nonconstant frequencies with multiplicity at least 2 (the lcm is unchanged even if the contributions from ±1 to degree one vanished). Likewise the constant coefficient's period is forced by simple poles of orders 7, 48, 52, 62, 64 and 106, with lcm 28,706,496. As the series is proper, no finite initial polynomial correction is needed.

For the top two coefficients expand at z=1 and z=−1. If A₄,A₃ are the coefficients of (1−z)^−4 and (1−z)^−3, and B₃ that of (1+z)^−3, then the cubic coefficient is A₄/6 and the quadratic coefficient is A₄ + A₃/2 + (−1)^d B₃/2. The exact numerator evaluations in the replay give the fractions above and independently reproduce the cone-volume leading coefficient.

The [392-row Ehrhart calculation](https://github.com/eliottcassidy2000/math/blob/df5b0784b121f8a086e57546b53001b7c3345be6/research/septenary392-order21-ehrhart-exact-two-billion-period.md) asks whether primitive periods survive; [clock versus cokernel](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) suggests keeping each period's multiplicity, not just the lcm; and the [floor split in inverse-log reset counts](https://github.com/eliottcassidy2000/math/blob/a5a75de1d8f5c02dff20dce533260197db0cb21d/research/gilbreath-finite-prefix-reset-all-log-orders-stieltjes.md) similarly separates a dominant average from the data retained in lower-order terms.

## Exact replay

```js
function model(d){
 const C=[];for(let h=0;6*h<=d;h++)for(let y=h%2;y<=h;y+=2){
   if(6*h+y>d||7*h+y<d)continue;
   const lo=Math.max(0,17*h+4*y-3*d,5*d-31*h-12*y),hi=Math.min(8*h+y-d,d-4*h-3*y);
   const c=lo+((5*d-43*h-lo)%8+8)%8;
   if(c<=hi)C.push([h,y,c,1+Math.floor((hi-c)/8)]);
 }
 return C;
}
const gc=(a,b)=>b?gc(b,a%b):Math.abs(a);
const F=[[0,1,0,0],[0,0,1,0],[0,1,-1,0],[0,0,0,1],[1,-6,-1,0],[-1,7,1,0],[3,-17,-4,1],[-5,31,12,1],[-1,8,1,-1],[1,-4,-3,-1]];
const det=A=>A.length===1?A[0][0]:A[0].reduce((s,x,i)=>s+(i%2?-1:1)*x*det(A.slice(1).map(r=>r.filter((_,j)=>j!==i))),0);
const rays=new Map;
for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++)for(let k=j+1;k<F.length;k++){
 let A=Array.from({length:4},(_,t)=>(t%2?-1:1)*det([F[i],F[j],F[k]].map(row=>row.filter((_,l)=>l!==t))));
 if(!A[0])continue;if(A[0]<0)A=A.map(x=>-x);
 if(F.some(row=>row.reduce((s,x,l)=>s+x*A[l],0)<0))continue;
 const g=A.reduce(gc,0);A=A.map(x=>x/g);
 let m=1;while(m*(A[1]-A[2])%2||m*(A[3]-5*A[0]+43*A[1])%8)m++;
 A=A.map(x=>x*m);rays.set(A.join(),A);
}
const B=[...rays.values()],N=B.map(x=>x[0]).sort((a,b)=>b-a).slice(0,4).reduce((s,x)=>s+x,0);

const degrees=B.map(q=>q[0]),sum=degrees.reduce((s,x)=>s+x,0), g=Array.from({length:sum+1},(_,d)=>BigInt(model(d).reduce((s,x)=>s+x[3],0)));
for(const d of degrees)for(let i=sum;i>=d;i--)g[i]-=g[i-d];
function trim(a){while(a.length>1&&a.at(-1)===0n)a.pop();return a;}
function divide(a,b){
 a=a.slice();const Q=Array(Math.max(1,a.length-b.length+1)).fill(0n);
 for(let i=a.length-b.length;i>=0;i--){const q=a[i+b.length-1];Q[i]=q;for(let j=0;j<b.length;j++)a[i+j]-=q*b[j];}
 return [trim(Q),trim(a)];
}
const phi=[null];
for(let d=1;d<=Math.max(...degrees);d++){
 let f=Array(d+1).fill(0n);f[0]=-1n;f[d]=1n;
 for(let e=1;e<d;e++)if(d%e===0){const [q,r]=divide(f,phi[e]);if(r.some(Boolean))throw Error("cyclotomic division");f=q;}
 phi.push(f);
}
let period=1, data=[];
for(let d=1;d<phi.length;d++){
 const e=degrees.filter(x=>x%d===0).length;if(!e)continue;
 let f=g,n=0;while(n<e){const [q,r]=divide(f,phi[d]);if(r.some(Boolean))break;f=q;n++;}
 if(n<e)period=period/gc(period,d)*d;
 data.push([d,e,n]);
}
const evalp=(a,x)=>a.reduceRight((s,t)=>s*x+t,0n), evalder=a=>a.reduce((s,t,i)=>s+t*BigInt(i),0n);
const gBig=(a,b)=>b?gBig(b,a%b):a<0n?-a:a;
function frac(a,b){const q=gBig(a,b);return [String(a/q),String(b/q)];}
let f=g;
for(let i=0;i<5;i++)f=divide(f,[-1n,1n])[0].map(x=>-x); // monic division z-1, then negate
const dprod=degrees.reduce((s,x)=>s*BigInt(x),1n), S0=evalp(f,1n), S1=evalder(f), dSlope=BigInt(degrees.reduce((s,x)=>s+x-1,0));
let atNeg=g;for(let i=0;i<4;i++)atNeg=divide(atNeg,[1n,1n])[0];
const dm=degrees.reduce((s,x)=>s*BigInt(x%2?2:x),1n);

const peaks=[3,2,1,0].map(j=>data.filter(([,e,c])=>e-c>=j+1).map(x=>x[0]).reduce((s,d)=>s/gc(s,d)*d,1));
if(sum!==416||trim(g).length!==397||g.filter(Boolean).length!==263||peaks.join()!=="1,2,624,28706496")throw Error("periods");
if(frac(S0,6n*dprod).join()!=="2944525,107477121024"||
frac((4n+dSlope)*S0-2n*S1,4n*dprod).join()!=="46265537,71651414016"||
frac(evalp(atNeg,-1n),2n*dm).join()!=="95,2822144")throw Error("top terms");

```
