# The eight-lift disjoint placement has sharp span 1,552

At unit scale and drift five, take all eight marked nine-prime charts once, with disjoint closed intervals. The exact minimum full span over **arbitrary** placements is **1,552**. There are exactly **50** marked placements at the minimum, after translating the first root to zero and retaining left-to-right orientation. This closes the gap left by the [cube result](https://github.com/eliottcassidy2000/math/blob/23ab74c2cd3968ef11b6473338fd02d216f16888/research/euler-gilbreath-eight-lift-cube-grid.md) (span 3,778) and the [shorter irregular certificate](https://github.com/eliottcassidy2000/math/blob/fbe28483004e28409460412f7004a9f1483fcbfd/research/erdos-gilbreath-eight-lift-irregular-root-span-2560.md).

```
root      0   84   252   420   630   1050   1344   1470
chart     0    1     7     2     3      4      6      5
```

Chart IDs and offsets are the standard three selectable sites with compulsory offsets 0,22,30,52,60,82. This layout has root phase **223831496920577200391531467 mod 557940830126698960967415390**. That phase leaves **118** unresolved even offsets among the 705 holes; the rest are covered by the ordinary wheel. Assigning one fresh guard per remaining hole gives a conditional template for 72 consecutive primes. Neither prime realization nor minimum guard count is asserted.

## Exact finite reduction

All eight roots are congruent mod 2. The compulsory offsets occupy two residues mod 3 and six residues mod 7. Two different translations of a set missing just one residue on a prime cycle have full union. Thus all roots are congruent mod 42; after the first root is set to zero, scan the labeled slots 0 through 35 in units of 42. A span smaller than 1,552 would use a strict subset of these slots. Distinct occupied slots must be separated by at least two because each chart has span 82.

There are eight choices of the chart at zero. First branch on one omitted residue for each prime in 5,11,13,17,19,23. Each omitted residue filters the legal starts for every chart independently. Then place the remaining charts in their smallest available domains, excluding adjacent occupied slots, and update the union of occupied residues for every prime through 71. Reject any full union. Every admissible placement has at least one omitted residue at every prime and therefore appears in this recursion. Different omission branches can lead to the same placement, so deduplicate the labeled slot vectors. Primes larger than 72 cannot rule out a placement of 72 marks. No ordering or affine-root assumption is used.

## Replay
```js

const maxRoot=1470,slots=maxRoot/42+1,ps=[5,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71];
const bits=Array.from({length:slots},(_,i)=>1n<<BigInt(i)),all=(1n<<BigInt(slots))-1n;
const C=Array.from({length:8},(_,j)=>[0,22,30,52,60,82,...Array.from({length:3},(_,i)=>10+30*i+2*(j>>i&1))]);
const masks=ps.map(p=>C.map(v=>bits.map((_,i)=>v.reduce((a,x)=>a|(1n<<BigInt((x+42*i)%p)),0n))));
const full=ps.map(p=>(1n<<BigInt(p))-1n);
const domains=ps.map((p,k)=>Array.from({length:p},(_,r)=>C.map((_,j)=>bits.reduce((x,b,i)=>x|(((masks[k][j][i]>>BigInt(r))&1n)?0n:b),0n))));
const idx=b=>b.toString(2).length-1;
const pc=b=>{let n=0;while(b){n++;b&=b-1n}return n};
const slotForbid=bits.map(b=>b|(b<<1n)|(b>>1n));let best=slots-1,out=[],phaseNodes=0,leafNodes=0,prunes=0,wins=0;
function ass(D,V,A){
 leafNodes++;
 const limit=(1n<<BigInt(best+1))-1n;
 let k=-1,d=slots+1;
 for(let i=0;i<8;i++)if(A[i]===-1){
   const q=pc(D[i]&limit);if(!q)return;
   if(q<d){d=q;k=i}
 }
 if(k<0){const b=Math.max(...A);if(b<best){best=b;out=[]}if(b===best){out.push(A.slice());wins++}return}
 for(let B=D[k]&limit;B;B&=B-1n){
  const x=idx(B&-B);
  const U=V.map((a,i)=>a|masks[i][k][x]);if(U.some((u,i)=>u===full[i]))continue;
  const E=D.map(s=>s&~slotForbid[x]);
  A[k]=x;ass(E,U,A);A[k]=-1;
 }
}
function phase(D,Z,k){
 phaseNodes++;
 const lim=(1n<<BigInt(best+1))-1n;
 let U=0n;
 for(let i=0;i<8;i++)if(i!==Z){D[i]&=lim;if(!D[i])return;U|=D[i]}
 if(pc(U)<7)return;
 
 if(k===6){
   const A=Array(8).fill(-1);A[Z]=0;ass(D,ps.map((_,i)=>masks[i][Z][0]),A);return;
 }
 for(const m of domains[k])if(m[Z]&1n){
   const E=D.map((d,j)=>d&m[j]);if(E.every(Boolean))phase(E,Z,k+1)
 }
}
for(let z=0;z<8;z++){
 phase(C.map((_,j)=>j===z?1n:all&~3n),z,0);

}
const layouts=[...new Map(out.map(a=>[a.join(),a.map(x=>42*x)])).values()];
if(best*42!==1470||!layouts.length)throw Error("search");
if(layouts.length!==50||phaseNodes!==12411||leafNodes!==1344)throw Error("wrong count");
console.log({span:best*42+82,layouts:layouts.length,phaseNodes,leafNodes});
```
