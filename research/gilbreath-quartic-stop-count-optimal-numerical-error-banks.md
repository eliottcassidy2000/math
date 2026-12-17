# Quartic stop-count decoding with numerical errors and replaced readings

The [two-count decoder](https://github.com/eliottcassidy2000/math/blob/13494f96cfa567ef765d3bf14afbd2e7c4b80eda/research/gilbreath-quartic-alias-two-count-palette-decoder.md) separates the 81 legal maximal palettes by counting full-lap stops at two intercepts. Here the answers are integers, so there are two different noise models. Neither result refers to actual prime runs or to Boolean legality of arbitrary markings.

## Small numerical errors in both counts

Over the full 2,145 intercept phases, the best possible two-read L-infinity separation between distinct palettes is **7**. Exactly two unordered pairs attain it:
```
(75,780) and (1926,2100).
```
Thus two counts tolerate an error of up to three units **in each read**, with exact unique decoding. No two counts can guarantee decoding with four units of error in each read. The necessity and sufficiency are just the overlap condition for two integer L-infinity balls. In contrast, a two-read bank chosen merely for injectivity need not have any numerical noise tolerance.

## Arbitrarily replaced counts and visible erasures

The following ordered bank has the property that **any two** readings distinguish all 81 palettes:
```
0,3,6,15,30,45,75,90,150,180,375,405.
```
For t arbitrary replacements and s visible erasures, a prefix of length 2t+s+2 gives an optimal bank whenever that length is at most 12. For example, (0,3,6) handles one missing count, and (0,3,6,15) handles one arbitrary wrong count. Pairwise injectivity gives Hamming distance at least n−1 for a bank of length n, so the bound suffices. Conversely no single count is injective, hence in any nonempty n-read bank some pair of palettes agrees on at least one coordinate; distance cannot exceed n−1. The usual Hamming argument gives n>=2t+s+2. This lower bound is for fixed banks.

## Complete replay

To test separation >=h, for each intercept mark the palette pairs whose stop counts differ by less than h. Two intercepts pass iff their marked pair sets are disjoint. The replay uses the original additive count rule. Exact counts for a single lap already account for every root in j, not just whether a stop exists.

```js

const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015;
const norm=x=>((x%Q)+Q)%Q;
const shifts=[];
for(let s=0;s<Q;s++){
 if(!D.every(d=>P.some(p=>(s+d)%p===0)))continue;
 const A=D.reduce((m,d,i)=>m|(P.slice(0,4).some(p=>(s+d)%p===0)?1<<i:0),0);
 const B=N.reduce((m,d,i)=>m|(P.some(p=>(s+d)%p===0)?1<<i:0),0);
 shifts.push([s,A,B]);
}
const f=Array.from({length:Q},(_,j)=>norm(norm(j*j)**2+3*j));
const counts=Array.from({length:9},()=>new Uint16Array(Q));
for(let i=0;i<9;i++){
 let e=i?1<<(i-1):0;
 const C=counts[i], A=shifts.filter(([s,a,b])=>(a&(255^e))===(255^e)&&(b&e)===e);
 for(const [s] of A)for(const t of f)C[norm(s-t)]++;
}
const E=Array.from({length:256},(_,e)=>e).filter(e=>!((e>>4)&e&15));
const read=b=>E.map(e=>counts[0][b]+counts.slice(1).reduce((v,c,i)=>v+((e>>i)&1)*(c[b]-counts[0][b]),0));

const Y=Array.from({length:2145},(_,b)=>read(b));
const pairs=[];for(let i=0;i<81;i++)for(let j=0;j<i;j++)pairs.push([i,j]);
const masks=t=>Y.map(y=>{const a=new Uint32Array(102);
 pairs.forEach(([i,j],k)=>{if(Math.abs(y[i]-y[j])<t)a[k>>5]|=1<<(k&31);});return a;});
const compatible=(B,i,j)=>{for(let k=0;k<102;k++)if(B[i][k]&B[j][k])return false;return true;};
const B=masks(7), C=masks(8),opt=[];
for(let i=0;i<B.length;i++)for(let j=0;j<i;j++){
 if(compatible(C,i,j))throw Error('separation eight');
 if(compatible(B,i,j))opt.push([j,i]);
}
if(JSON.stringify(opt)!=='[[75,780],[1926,2100]]')throw Error('optimal pairs');
const F=masks(1), bank=[0,3,6,15,30,45,75,90,150,180,375,405];
for(let i=0;i<bank.length;i++)for(let j=0;j<i;j++)if(!compatible(F,bank[i],bank[j]))throw Error('bank');
if(Math.max(...Y.map(y=>new Set(y).size))!==76)throw Error('one-read bound');
```
