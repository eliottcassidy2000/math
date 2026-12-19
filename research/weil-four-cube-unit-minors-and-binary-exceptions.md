# Every six-vertex binary spanning set of the four-cube has a unit minor

For the [optimal rank-five punctured cube banks](https://github.com/eliottcassidy2000/math/blob/b9c235c2a4c17e6207803d59b2f942bb207f34c0/research/weil-rank-five-universal-row-banks-four-to-seven-erasures.md), all-prime generation follows by a distance argument. The [rank-four census](https://github.com/eliottcassidy2000/abstract-structures/blob/6aa066543df142abc08a15fbcce09db70bacb62c/abstract-concepts/four-erasure-rank-four-universal-eleven-row-bank.md) suggested a stronger test: a surviving subset should contain one minor of determinant ±1. The result below is stronger than required by the optimal banks.

A set of at least six vertices of {0,1}^4 has a unit minor in its augmented rows (1,x) if and only if it affinely spans over F₂. At size five the only exceptions to the equivalence are the sixteen coordinate-flips of
     
    {0000, 0111, 1011, 1101, 1110}.

Furthermore every nine-vertex survivor contains at least **55** distinct unit minors. Exactly 80 of the 11,440 nine-vertex sets attain 55.

## Local exchange proof

The determinant of five augmented rows has absolute value at most three: double the last four columns and subtract the first, then apply Hadamard's determinant inequality to the resulting sign matrix, giving 5^(5/2)/16<4. Thus a binary basis is either unit or has absolute determinant three. The exact five-set census below identifies the sixteen determinant-three bases as precisely the flips of the displayed model.

In the model, the four nonzero vertices are the columns of J−I. For any additional vertex x of Hamming weight w the barycentric coordinates on those four vertices are w/3−x_i; the coefficient of 0000 is 1−w/3. If w=1 pick a zero coordinate; if w=2 pick a one coordinate; if w=4 pick the coefficient of 0000. A coefficient of ±1/3 therefore exists in all cases. Replacing that vertex in the determinant-three basis yields a determinant of ±1. Coordinate-flips preserve the absolute determinant by integral affine changes. Conversely a unit determinant stays nonzero modulo 2.

This shows why affine binary rank is enough with just one extra vertex in this cube, even though it is not enough for the smallest basis alone. At size nine binary rank is automatic (every proper affine binary hyperplane has only eight vertices); exact unit-minor multiplicities then follow from the subset sum over all unit five-sets.

## Replay

```js
const v=Array.from({length:16},(_,i)=>[1,0,1,2,3].map((j,k)=>k?i>>j&1:1));
const det=a=>a.length===1?a[0][0]:a[0].reduce((s,y,j)=>s+(j%2?-1:1)*y*det(a.slice(1).map(r=>r.filter((_,k)=>k!==j))),0);
const pc=new Uint8Array(65536), f=new Uint16Array(65536);
for(let i=1;i<65536;i++){pc[i]=pc[i>>1]+(i&1);if(pc[i]===5)f[i]=+(Math.abs(det(v.filter((_,j)=>i>>j&1)))===1)}
for(let j=0;j<16;j++)for(let i=0;i<65536;i++)if(i>>j&1)f[i]+=f[i^(1<<j)];
const seed=[0,7,11,13,14], bad=new Set(Array.from({length:16},(_,a)=>seed.reduce((s,x)=>s|(1<<(x^a)),0)));
for(let i=0;i<65536;i++)if(pc[i]===5){const D=Math.abs(det(v.filter((_,j)=>i>>j&1)));if((D===3)!==bad.has(i)||D>3)throw Error("classification");}
let min=Infinity, ct=0;for(let i=0;i<65536;i++)if(pc[i]===9){if(f[i]<min){min=f[i];ct=0}if(f[i]===min)ct++;}
if(min!==55||ct!==80)throw Error("minimum");
console.log({min,ct,bad:bad.size});
```

The result is for a specified Boolean cube and does not assume that any integral bank with maximal-minor gcd one contains a unit minor.
