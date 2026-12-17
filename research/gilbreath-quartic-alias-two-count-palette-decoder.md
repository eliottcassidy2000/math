# Two phase-count reads identify the whole quartic palette

On the 81 *legal maximal* settings of the [quartic alias switch](https://github.com/eliottcassidy2000/math/blob/deb4b6d11e381fd53c96c1d680450f42717969fa/research/gilbreath-quartic-eight-core-four-conflict-alias-switch.md), a read at intercept b returns the exact number of simultaneous stops in one full period. **Two reads are necessary and sufficient** to recover the entire request mask, hence also which owners have aliases (not their alias digits). Intercepts 0 and 3 suffice. Not even the best single count separates more than 76 of the 81 possible settings. This does not decide validity when an arbitrary illegal setting is admitted; it is separate from the eight-intercept Boolean legality test.

The [disjoint exchange law](https://github.com/eliottcassidy2000/math/blob/0c0e5896fc1bcf295a8a3e40f67b31e52f648591/research/gilbreath-quartic-alias-all-erasure-horizons-and-additive-stop-count.md) allows exact count projection on named cuts. Subtract the empty-palette count at each intercept. In offset order 60,62,66,68,−30,−28,−24,−22 the two rows of singleton increments are:

```
0: -50 -10 -36 -11 -40 -11 -32 -10
3:   0 -23 -92 -48   0 -20 -88 -48
```

Add columns for the requested offsets. The two resulting sums distinguish all 3^4 selections of at most one from each opposing pair. For the lower bound one need only check b mod 2145: the per-period count is a sum over shift phases of products of local root counts, and each factor at 7 is exactly one. This simplification is *not* valid for chronology. Replay computes counts directly by adding one to b=s−f(j) for each allowed s and j, then constructs all 81 answers from singleton increments. The empty counts at 0 and 3 are 130 and 182.

This is a modular decoder, not a statement about actual primes.

```js
const replay=()=>{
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
const max=Math.max(...Array.from({length:2145},(_,b)=>new Set(read(b)).size));
const A=read(0),B=read(3);
if(max!==76||new Set(A.map((x,i)=>x+513*B[i])).size!==81)throw Error("decoder");
return [max,counts[0][0],counts[0][3]];
};
replay();
```
