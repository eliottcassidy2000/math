# The two 60-word elliptic tournament sectors are signed-isometric

The mixed interval sector and the pure-five/nonzero-31-midpoint corner in the [equal-price distance factorization](https://github.com/eliottcassidy2000/math/blob/7330e544adb53c81c18d47bf2e7ff004198156d8/research/elliptic-level11-optimal-orientation-pair-distance.md) have the **same entire distance law**. Their equal variance is not just a moment coincidence. In fact a fixed signed permutation of the twenty recorded bits maps one 60-word set onto the other. This concerns the finite sign readouts of two distinct sectors, not identification of their original geometry, elliptic operations, or rational rank.

In the corner indexing of the [signed-cycle enumeration](https://github.com/eliottcassidy2000/math/blob/fba8ead681dcb0e62203250ec4be984eaf179474/research/elliptic-level11-weighted-optimal-orientation-degeneracy.md), define interval coordinate j to be corner bit at position P[j] XOR F[j], using zero-based indices:

    P = 19,6,15,2,11,18,7,14,3,10,9,16,5,12,1,8,17,4,13,0
    F = 0,1,1,0,0,1,1,0,0,1,1,0,0,1,1,0,0,1,1,0

Here the interval set consists of all cyclic shifts of the supports of lengths 9, 10, and 11. The permutation is bijective and the fixed flips preserve the symmetric-difference metric, including global complement. Thus every pair and every higher distance configuration transports. In particular the two degree distributions, or even the full distance matrix up to relabeling, cannot distinguish these sectors. Retaining the named points and their operations can.

## Exact certificate

```js
const edges=[1,3].map((d,k)=>Array.from({length:20},(_,i)=>{
  const a=i%2,b=i>>1;
  return [2*((b+(k?1:4))%10)+(a+d)%2,((a+d)>>1)&1];
}));
const cycles=[], seen=new Set();
for(let i=0;i<20;i++)if(!seen.has(i)){
  let v=[],j=i; while(!seen.has(j)){seen.add(j);v.push(j);j=edges[0][j][0]}
  cycles.push(v);
}
const assignments=cyc=>cyc.flatMap((_,defect)=>[0,1].map(first=>{
  let word=0,x=first;
  cyc.forEach((i,j)=>{word|=x<<i; x^=edges[0][i][1]^(j===defect?1:0)});
  return word;
}));
let count=0,A=[];
for(const a of assignments(cycles[0]))for(const b of assignments(cycles[1])){
  const w=a|b;
  const loss=edges[1].reduce((t,[j,s],i)=>t+(((w>>i)^(w>>j)^s)&1),0);
  if(loss===2){count++;A.push(w);}
}
if(count!==60)throw Error(count);
const P=[19,6,15,2,11,18,7,14,3,10,9,16,5,12,1,8,17,4,13,0], F=[0,1,1,0,0,1,1,0,0,1,1,0,0,1,1,0,0,1,1,0];
if(new Set(P).size!==20 || new Set(A).size!==60)throw Error("input");
const Z=new Set(A.map(w=>P.reduce((a,i,j)=>a+((((w>>i)&1)^F[j])<<j),0)));
const expected=new Set();
for(const l of [9,10,11])for(let s=0;s<20;s++){
  let w=0;for(let j=0;j<l;j++)w|=1<<((s+j)%20);
  expected.add(w);
}
if(Z.size!==60 || [...expected].some(x=>!Z.has(x)))throw Error("isometry");
```

For a direct scalar check, the interval pair distribution has numerator
`3,8,12,8,10,8,10,8,10,8,10,8,10,8,10,8,10,8,12,8,3`
and denominator 180. Multiplying numerator and denominator by 20 yields exactly the published corner polynomial, coefficient for coefficient. The coordinate map establishes more than this aggregated check.
