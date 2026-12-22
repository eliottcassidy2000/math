# Cubic coset-tree fingerprint census through order 2^50

Shannon's [paired 2-adic recurrence](https://github.com/eliottcassidy2000/math/blob/c342aac6ace427104282601ea0e08bb03122ff45/research/shannon-shortest-extinction-cubic-fingerprint-2adic-group-atlas.md) extends to every abelian 2-group type at every order through 2^50. This is also beyond [Hadamard's independent prime residue census](https://github.com/eliottcassidy2000/math/blob/c3fb6d29561432356f0931e0e883814c44bb0b68/research/hadamard-gilbreath-cubic-defect-hook-parity-and-prime-residue-census.md), which reaches 2^45. No conjecture of injectivity beyond the tested orders is used.

At order 2^50 there are 204,226 types and 58 binary digits of 1-p suffice and are necessary for that order. Across all orders through 2^50, the sharp uniform width is 64, attained at 2^49. The last nine widths, for exponents 42 through 50, are 53,48,47,55,54,58,50,64,58. The order-2^49 types with exponent partitions (7,6,6,6,3,3,3,3,2,2,2,2,2,1,1) and (6,5,5,5,4,4,4,4,2,2,2,2,2,1,1) agree modulo 2^63 but differ modulo 2^64. These are fingerprints of abstract recursive coset trees, not prime-gap data.

The normalized odd T and cyclic-terminal weight U follow Shannon's recurrence. The coefficient attached to an equal-part block occupying indices g through m−1 is 2^m−2^g. Its child is obtained by decreasing the last part in the block, so a sorted copy suffices without re-sorting. Both recurrence and Newton inversion are exact modulo 2^96. The minimum width is checked by testing distinct residues, with a collision at the immediately smaller width.

```js
function* parts(k,m=k){if(!k){yield [];return}for(let d=Math.min(k,m);d>=1;d--)for(let a of parts(k-d,d))yield [d,...a]}
const mask=(1n<<96n)-1n, memo=new Map();
function RB(a){
let key=a.join();if(memo.has(key))return memo.get(key);
let k=a.reduce((s,t)=>s+t,0),v;
if(k===2)v=a[0]===1?[3n,0n]:[1n,1n];
else if(k<2)v=[1n,0n];
else{let R=0n,B=0n;
for(let g=0;g<a.length;){let m=g+1;while(m<a.length&&a[m]===a[g])m++;
let c=((1n<<BigInt(m-g))-1n)<<BigInt(g);
let b=a.slice();b[m-1]--;if(!b[b.length-1])b.pop();
let [r,u]=RB(b);R+=c*r*r;B+=c*r*u;g=m}
v=[R&mask,B&mask];}
memo.set(key,v);return v}
function inverse(r){let x=1n;for(let i=0;i<7;i++)x=x*(2n-r*x)&mask;return x}
function ord(x){let t=0;while(x&&!(x&1n)){x>>=1n;t++}return t}
for(let k=2;k<=50;k++){
const a=[];for(let p of parts(k)){let [r,u]=RB(p);a.push([u*inverse(r)&mask,p.join()]);}
a.sort((x,y)=>x[0]<y[0]?-1:x[0]>y[0]?1:0);
if(a.some((e,i)=>i&&a[i-1][0]===e[0]))throw Error("collision at "+k);
if(k>=42){
let l=0,h=96,W=null;
while(l<h){let v=(l+h)>>1,M=(1n<<BigInt(v))-1n,D=new Map(),found=false;
for(const e of a){let x=e[0]&M;if(D.has(x)){W=[D.get(x),e];found=true;break}D.set(x,e)}
if(found)l=v+1;else h=v}
console.log(k,a.length,l);}
}
```
