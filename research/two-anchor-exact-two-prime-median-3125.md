# Exact median determinant for the fixed reserve {2,3} at D=N=3125

[Shannon's packing lower bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/427b353624776e250d81f2a729c915ad2de71b93/sources/two-anchor-fixed-reserve-packing-median-cost.md) places the median above 10^67. The exact value is
\[
\mathrm{median}=2^{889}3^{223}\quad(375\text{ decimal digits}).
\]
The worst mark costs \(2^{1575}3^{225}\) (582 digits). Their respective mark pairs are κ=358,2767 and κ=1503,1622, for the multiplier \(1+3125\kappa\bmod3125^2\). The paired marks are inverses and the corresponding signed exponent vectors are negatives. Only 51 of 3,125 marks have least determinant at most \(10^{67}\); 1,561 have determinant at most \(10^{374}\), and 1,567 have determinant at most \(10^{375}\).

## Compress by the tame clock before optimizing

In the signed unit group modulo \(3125^2=9765625\), the class of 2 has order \(3906250\). Indeed modular powers at that exponent, its half and its fifth are −1, 6139557, and 1953124; the last two are not ±1. This is the entire signed unit group. The class of 3 is \(2^{1920607}\); at the lower modulus 3125 the order of 2 up to sign is 1250. These claims are checked by the integer replay, including the exact bijection of the exponent multiples of 1250 onto the principal marks with the unique sign that is 1 modulo 3125.

The [primitive reserve formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/85dcdd5878734433c314d49f401aeee5ff5e470c/sources/two-anchor-integral-gluing-allowed-bad-primes.md) identifies the cost of exponent (x,y) with the integer \(2^{|x|}3^{|y|}\). For each y, only one residue class of x modulo 1250 can land on a principal mark. Enumerate just that progression; project those candidates onto the marked residue via the larger signed clock. This is not a scan over all residue pairs or a logarithmic approximation to the determinant.

Start with the box \(|x|,|y|\le3000\), which supplies at least one admissible representative per mark. Let W be the greatest of these provisional per-mark minimum costs. Exact integer powers certify \(\lfloor\log_2 W\rfloor=1931\) and \(\lfloor\log_3 W\rfloor=1218\). Any exponent outside \([-1931,1931]\times[-1218,1218]\) already costs more than W, and cannot beat any provisional answer. Searching the latter box therefore certifies *all* per-mark minima. It happens that D is odd and opposite signs of a marked unit cannot both reduce to 1 modulo D, so this signed quotient has forgotten no choice relevant to the marked ratio.

This is an exact calculation for one fixed two-anchor arithmetic comparison, not a general growth law or absolute shtuka construction. Unlike the [general smooth-residue frontier table](https://github.com/eliottcassidy2000/absolute-shtuka/blob/aeb2ce44408e8f27d551535ed820928a3624cebc/sources/two-anchor-fixed-reserve-smooth-shortest-table.md), it only seeks the determinant and only visits exponent candidates for the principal marks.

## Replay (Node, integer comparisons only)

```js

const D=3125,M=D*D,ord=2*5**9,m=2*5**4;
const md=(x,k)=>(x%k+k)%k;
let a=1,b,tag=new Int32Array(D);
const nontrivial=x=>x!==1&&x!==M-1;
for(let j=0;j<ord;j++){if((j===ord/2||j===ord/5)&&!nontrivial(a))throw Error('short order');if(a===3||a===M-3)b=j;
 if(j%m===0){let z=a%D===1?a:M-a;if(z%D!==1)throw [j,z];tag[j/m]=(z-1)/D;}
 a=2*a%M;}
if(a!==M-1||b===undefined||new Set(tag).size!==D)throw [a,b];
function find(X,Y){
 const pow=(p,k)=>{const a=[1n];for(let i=1;i<=k;i++)a.push(a[i-1]*p);return a;};
 const q2=pow(2n,X),q3=pow(3n,Y);
 const best=Array(D).fill(null);
 for(let y=-Y;y<=Y;y++){const z=md(y*b,ord), x0=md(-z,m);
 for(let x=x0-Math.floor((x0+X)/m)*m;x<=X;x+=m){
 const t=tag[md(x+z,ord)/m],w=q2[Math.abs(x)]*q3[Math.abs(y)];
 if(!best[t]||w<best[t][0])best[t]=[w,x,y,t];}}
 return best;
}
const initial=find(3000,3000);if(initial.some(z=>!z))throw initial.filter(z=>!z).length;
const W=initial.reduce((a,[b])=>a>b?a:b,1n);
let X=0,Y=0,v=1n;for(;v<=W;v*=2n)X++; X--;v=1n;for(;v<=W;v*=3n)Y++;Y--;
const ordered=find(X,Y).sort((u,v)=>u[0]<v[0]?-1:u[0]>v[0]?1:0);
if(X!==1931||Y!==1218||b!==1920607||ordered[1562][0]!==2n**889n*3n**223n||ordered.at(-1)[0]!==2n**1575n*3n**225n)throw Error('certificate');
function show(e){let [a,x,y,t]=e;return [x,y,t,a.toString().length,a.toString().slice(0,12)];}
console.log({D,ord,m,b,X,Y,median:ordered.slice(1560,1565).map(show),max:ordered.slice(-4).map(show),small:ordered.slice(0,7).map(show)});

```
