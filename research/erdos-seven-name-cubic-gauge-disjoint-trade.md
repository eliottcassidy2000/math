# A cubic gauge with seven essential names

[Lagrange's classification](https://github.com/eliottcassidy2000/math/blob/9d963db6dae7bbc489de81b45f8f86857d25e5a8/research/lagrange-ten-slab-six-name-cubic-gauge-classification.md) fixes six names and splits the gauge into a 2-factor and a pentagon. It does not exhaust the cubic layer. A pentagon switch and a marked transposition can change disjoint sets of cells, producing an exactly seven-name gauge.

Use names 0,...,9, with masks as usual. On the first six names take the same hexagon G with edge masks (3,6,12,24,33,48). Take pentagon H with masks (6,12,24,34,48) to get f, and H' with masks (6,20,24,34,40) to get g, using the named member 0. Let τ exchange 1 and 6 and write f^τ(x)=f(τx). Put Q=f^τ+(g−f). The pentagon trade is exactly (x_1−x_0)(x_2−x_5)(x_3−x_4)/4 for coordinates in {−1,+1}. This exchanges two disjoint pairs of pentagon edges; the product isolates the three opposite-pair choices. On the five-of-ten slice the nonzero sites of this trade are disjoint from the nonzero sites of f^τ−f, as the finite replay checks. Hence Q is Boolean: each site is f, f^τ, or g, never a sum of two changes. Every summand lies in the cubic layer, which is invariant under coordinate exchange.

Only names 7,8,9 can be swapped individually without changing Q. They are one equivalence class, and the other seven classes are singletons. Because the total subset weight is fixed, a support may omit a full class of unused names, but any two omitted names must be interchangeable. Thus the minimum support of Q is exactly seven, not six in another labeling. The switched row sums are +9 for the intersection-parity kernel and −7 for the geometric majority kernel.

```js
const G=new Set([3,6,12,24,33,48]);
const H=new Set([6,12,24,34,48]), J=new Set([6,20,24,34,40]);
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
function read(x,T){
 x&=63; const k=pc(x);
 if(k>3)return -read(x^63,T);
 if(k===0)return -5;
 if(k===1)return -1;
 if(k===2)return G.has(x)?-1:1;
 return x&1?(T.has(x^1)?1:-1):(T.has((x^63)^1)?-1:1);
}
const sw=(x,a,b)=>(((x>>a)^(x>>b))&1)?x^((1<<a)|(1<<b)):x;
const F=x=>read(sw(x,1,6),H)+read(x,J)-read(x,H);
const X=Array.from({length:1024},(_,x)=>x).filter(x=>pc(x)===5);
for(const x of X){
 const delta=read(x,J)-read(x,H);
 const Z=i=>x>>i&1?1:-1;
 if(delta!==(Z(1)-Z(0))*(Z(2)-Z(5))*(Z(3)-Z(4))/4)throw Error("trade");
 if(delta*(read(sw(x,1,6),H)-read(x,H))!==0||Math.abs(F(x))!==1)
  throw Error("overlap");
}
let fixed=[];
for(let a=0;a<10;a++)for(let b=a+1;b<10;b++)
 if(X.every(x=>F(x)===F(sw(x,a,b))))fixed.push([a,b]);
if(JSON.stringify(fixed)!=="[[7,8],[7,9],[8,9]]")throw Error("support");
for(const x of X.filter(x=>x&1)){
 let a=0,b=0;
 for(const y of X.filter(y=>y&1))if(x!==y){
  const t=pc(x&y);
  a+=(-1)**t*F(y);
  b+=Math.sign(2*t-5)*F(y);
 }
 if(a!==9*F(x)||b!==-7*F(x))throw Error("row sums");
}
```
