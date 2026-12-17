# Five arbitrary XOR reports still need thirteen cells for simultaneous mixed faults

On the [eleven-site 3-vs-4 exception menu](https://github.com/eliottcassidy2000/math/blob/58bf752a739e77961ec09ee693aa460157a9bc5a/research/fermat-gilbreath-eleven-site-gap-budget-deep-read.md), suppose one physical cell and one report can both be wrong. The output reports may be arbitrary fixed XORs of the selected cells, without any requirement that a report individually carry the classification bit. This closes the extension left by the [direct-repeat obstruction](https://github.com/eliottcassidy2000/math/blob/84f4227b455496e893959803e5cb1d69ad1c6fe7/research/gilbreath-direct-xor-pools-mixed-fault-overlap-obstruction.md).

**Sharp result.** Four XOR reports cannot work, even with all fifteen eligible cells. With **five reports, thirteen cells are necessary and sufficient**. In fact only one 13-cell selection works (there may be different encoders on that selection). Overlap and nonclassifier reports do not reduce the physical cost at five outputs. This is for fixed linear XOR reports, not general nonlinear trusted decoding.

## Fault criterion

Write f for the linear encoding over F₂ of the selected cells. The possible cross-class differences at the report interface after physical errors are f(v+e_i+e_j), for each true cross-class raw difference v; each e_i is a coordinate singleton or zero. The two report-error balls are disjoint iff **every** such difference has output Hamming weight at least three. Number physical ports by increasing depth and column, starting from zero as in the original replay. The eight distinct raw masks v before selecting sensors are
```
15044 23917 31 26550 13410 3769 3923 13704
```
and selection intersects each with the sensor mask. An explicit working input set and output membership columns (five low bits) are
```
port:    0  1  2  3  4  5  8  9 10 11 12 13 14
column: 16  2  1  4  8  4  2  2  1  4  8 16  1
```

## Structural reductions before the replay

1. **Fewer than five reports are impossible.** Pad outputs with zeros to four. For any cross-class difference let c=f(v) (weight at least three). If weight four, each input column has weight at most one, and all nonzero columns must be the same singleton or their difference would reduce c below weight three. Their sum cannot be c. If weight three, call the outside coordinate j. Every input column is either zero, e_j, or e_j+e_i for some inside coordinate i. At most one choice of inside i can occur across all columns, because two differing choices again reduce c below three. Their sum cannot be c in this case either.
2. **Five reports force raw distance at least five.** Distance at most two can be erased by the pair of allowed raw flips. If v has support three with columns a,b,d, the five points 0,a,b,d,c=a+b+d have pairwise distance ≥3 by the fault criterion. Append the parity bit to make distance ≥4 in length six. Five points are impossible: each coordinate gives at most six unordered cross pairs, hence the sum of distances is at most 36, but 10 pairs would each need four. For raw weight four, the corresponding four columns have pairwise distance ≥3 because removing the other two leaves that pair. After adding their parity bits, every coordinate must split the four points 2+2 and every pair has distance four: the six pair distances sum to ≥24 and the six coordinates contribute ≤24. Their XOR is zero, contradicting c≠0. Thus at least ten raw cells are needed by the original raw-distance ladder.
3. **Every raw weight-five difference outputs 11111.** This small check uses the same fault criterion: for c of weights 3,4,5, normalize c to 7,15,31 by a report permutation, then list the multisets of five columns that sum to c and meet the one-/two-column removals. The first two have zero possibilities. For 31 there are exactly six: the five distinct singletons, or a singleton center e_h and the other four singletons each XORed with e_h. One can reproduce the check by growing a nondecreasing list of five columns from 0…31, rejecting z if pop(c XOR z)<3 or pop(c XOR z XOR any previous column)<3, and retaining only lists with XOR c. This quotient lets us pin one weight-five support with only six initial possibilities up to permutations of report coordinates.

There is always a weight-five witness among the cross-class pairs even on the full fifteen-cell set, by the original minimum-distance upper bound. Every viable bank therefore has such a witness. Pins on it and the equations f(v)=31 for all the other weight-five supports are binary elimination with five-bit right-hand sides. Every remaining forbidden cross-class ambiguity gives a constraint on an XOR of the free five-bit variables. The replay intersects allowed values for equal supports, then branches only on free columns. It exhausts these candidate banks:
```
selected cells        10  11  12  13
raw distance ≥5        1  10  28  28
admit five reports     0   0   0   1
```

```js

const pc=new Uint8Array(32768);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
const dif=[15044,23917,31,26550,13410,3769,3923,13704],out=[];
const set=m=>Array.from({length:15},(_,i)=>i).filter(i=>m>>i&1);
for(let k=10;k<=13;k++){
 let hit=0,tot=0,wit=null;
 for(let m=0;m<32768;m++){
  if(pc[m]!==k||dif.some(z=>pc[z&m]<5))continue;
  tot++;
  const V=dif.map(z=>z&m),es=V.filter(z=>pc[z]===5),fix=set(es[0]),sens=set(m),B=new Set;
  for(const d of V){B.add(d);for(const i of sens){B.add(d^(1<<i));for(const j of sens)if(j<i)B.add(d^(1<<i)^(1<<j));}}
  for(let h=-1;h<5;h++){
   const E=new Int32Array(15),C=new Int32Array(15),val=[];let ok=true;
   function add(z,c){while(z){let i=31-Math.clz32(z);if(!E[i]){E[i]=z;C[i]=c;return true;}z^=E[i];c^=C[i];}return c===0;}
   fix.forEach((i,j)=>{val[i]=(1<<j)^((h>=0&&h!==j)?1<<h:0);add(1<<i,val[i]);});
   for(const z of es)if(!add(z,31)){ok=false;break}
   if(!ok)continue;
   const free=sens.filter(i=>!E[i]),U=1<<free.length,perm=Array.from({length:32},(_,d)=>{let a=0;for(let e=0;e<32;e++)if(pc[d^e]>=3)a|=1<<e;return a});
   const H=new Int32Array(U);H.fill(-1);
   function red(z,c){for(let i=14;i>=0;i--)if((z>>i&1)&&E[i]){z^=E[i];c^=C[i];}let y=0;free.forEach((i,j)=>y|=(z>>i&1)<<j);return [y,c];}
   for(const z of B){const [y,c]=red(z,0);H[y]&=perm[c];if(H[y]===0){ok=false;break}}
   if(!ok||!(H[0]&1))continue;
   let A=[];for(let i=1;i<U;i++)if(H[i]!==-1)A.push([i,H[i],0]);
   function dfs(rem,S){
    if(!rem)return S;
    let j0=-1,avail=0,best=33;
    for(let j=0;j<free.length;j++)if(rem>>j&1){let l=-1;
     for(const [z,a,c] of A)if((z&rem)===(1<<j)){let b=0;for(let f=0;f<32;f++)if(a>>f&1)b|=1<<(f^c);l&=b;if(!l)break}
     if(!l)return null;const w=pc[l&32767]+pc[(l>>>15)&32767]+(l>>>30&1)+(l>>>31);
     if(w<best){best=w;j0=j;avail=l;}}
    for(let t=0;t<32;t++)if(avail>>t&1){for(const a of A)if(a[0]>>j0&1)a[2]^=t;
     S[j0]=t;const o=dfs(rem^(1<<j0),S);if(o)return o;
     for(const a of A)if(a[0]>>j0&1)a[2]^=t;
    }return null;
   }
   const sol=dfs(U-1,[]);if(sol){const all=sens.map(i=>{let [z,c]=red(1<<i,0);sol.forEach((t,j)=>{if(z>>j&1)c^=t});return c});if([...B].some(z=>pc[sens.reduce((v,i,j)=>v^((z>>i&1)?all[j]:0),0)]<3))throw Error("bad");hit++;wit??=[m,sens,all,h];break;}
  }
 }
 out.push([k,tot,hit,wit]);
 if(hit)break;
}
if(JSON.stringify(out.map(x=>x.slice(0,3)))!=="[[10,1,0],[11,10,0],[12,28,0],[13,28,1]]")throw Error("optimum");

```

This extends the [disjoint report packing](https://github.com/eliottcassidy2000/math/blob/3d78fe663b2fbe9238f92aebb5f097c613373bb2/research/gilbreath-eleven-site-budget-disjoint-xor-pools.md). It treats corrupted data inside the transform differently from corrupted reports outside it, as in the [Paley shared-edge observer](https://github.com/eliottcassidy2000/math/blob/35004d59718cf3c9f336648fe70f492e00a5cfb1/research/paley-seven-sparse-shared-edge-winding-bank-sharp-frontier.md), but no prime-run length theorem is inferred.
