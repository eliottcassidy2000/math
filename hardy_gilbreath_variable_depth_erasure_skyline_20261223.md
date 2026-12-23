# Variable-depth Gilbreath erasure skyline and minimal parity-bit cost

2026-12-23. Improve the leading seed certificate 51ab1d42: 6,576 of 16,384 individual half-gap heights can remain ambiguous, or 1,246 exact integer measurements can be converted to parity-only measurements in the count-optimized bank. Only ONE parity bit per selected block is needed, not a separately supplied parity tape. This is a finite prefix certificate, not a theorem about infinite prime gaps.

## Exact sufficient condition for variable-depth composition
Let disjoint blocks I=[a,b] and J=[c,e], b<c, have certified full-cone erasure depths d_I,d_J relative to a common reference tape. They are compatible whenever
  c-b > min(d_I,d_J).
The left-moving dependency cone of J and right boundary of I first can meet at depth c-b. Before that their modified cells have disjoint output cones. Under the strict inequality, one block is erased before any meeting can occur. For ANY family satisfying this condition pairwise, all blocks can be changed independently: by induction on depth, each row is the reference row patched with the single-block variations on active cones. At an output gate at most one of the unerased single-block variations can contribute. If two active variations could reach that same output at depth t, then t>=c-b and both d>=t, violating the condition. The exact erasure at depth d follows even for choices on opposite sides of sign changes. Consequently the combined row at max d equals the reference.

The strict inequality is sufficient; no assertion that equality always causes a failure. Adjacent-pair sum readings plus one parity bit determine a block's entire finite family. To verify a proposed selection from coarse data, reconstruct an arbitrary compatible reference, then test each selected block against THIS reference in its local collar (which may contain representative values of another block). Pairwise composition then proves the whole product. The replay below explicitly tests against this reconstructed reference rather than relying on unknown original heights inside selected blocks.

## Optimal scheduling in the pairwise compatibility model
Scan positions i from left to right, jumping over a selected block to avoid overlaps. For each previously selected block retain its right endpoint b and erasure depth d only while expiry b+d>=i. A candidate starting at i with depth v has a conflict precisely when an active prior endpoint b satisfies i-b<=v. Thus only the rightmost ACTIVE endpoint matters for the immediate decision. To predict all future decisions retain the skyline of pairs (b,b+d): a prior pair dominated by a later endpoint with at least as late an expiry can be forgotten forever. From right to left keep successively strictly greater expiries. Relative endpoint offsets are in [-D,-1] when d<=D; at most D positions and D depths, so the number of possible states is finite in D alone, regardless of physical tape length.

The dynamic program stores the best total weight for each skyline at each scan position; skip one site or take any compatible block, add its weight and update the skyline. Equal skylines have exactly the same future compatibility, so maximizing over these transitions is exact. This is a maximum-weight compatible family under the sufficient pairwise criterion, not a claim that all truly composable families obey that criterion.

## Result on the actual leading tape
Reuse the 48,433 candidates of length 2..10 and erasure depth <=16 from 51ab1d42. Two optimizers:
- Weight block length: 948 blocks, 6,576 ambiguous raw heights, 15,436 exact integer readings, 948 parity bits. Compatible tapes exceed 2^1098.
- Weight one per block: 1,246 blocks, 4,921 ambiguous raw heights, 15,138 exact integer readings, 1,246 parity bits. Compatible tapes exceed 2^1781.
The skyline DP visited 283,239 states with maximum 150 at any position; an uncompressed active-endpoint DP independently gave the same optimal objectives (319,788 states, peak 226). The selected skylines' full certificate checks on the reconstructed reference were 2,188 and 3,636 individual block alternatives respectively. Both had minimum pairwise compatibility slack one, true common row16 and entirely binary row64; early leading entries are unchanged by the blocks starting at index >=16. All 16,384 leading half-gap apexes are cold.

## Why the parity cost is sharp for this raw measurement family
All adjacent sums on a block determine every parity in terms of the parity of its first gap. Each retained block admits at least two even-separated parameter values, so the positive integer gauge interval also admits the opposite parity. If we erase the parity bit on every selected block, all 2^B block parity patterns are individually feasible and independent. The parity change is supported in the selected interior blocks. Rule 90 on the full retained cone, through depth D, is multiplication by a nonzero Laurent polynomial in the integral domain F_2[X,X^-1]. Thus distinct choices among those 2^B patterns give distinct row-D parities. No binary read strategy, adaptive or fixed, can certify the exact row for every such parity alternative using <B bits in the worst case. Reading the first gap parity of each block uses exactly B bits, and the erasure tests then certify the full integer row for the actual (certified) parity class. This lower bound concerns parity recovery under the given exact interval measurements, not the cost of computing the optimal block selection and not a claim that every alternate parity class admits magnitude erasure.

## Reproducible optimizer and verifier
Use the candidate-generation and prime-sieve code in 51ab1d42 (same variables candidates, g, cut, function step). The optimizer and certificate replay are:
```js
let starts=Array.from({length:cut},()=>[]);
for(let c of candidates)starts[c.a].push(c);
function optimize(mode){
 let maps=Array.from({length:cut+1},()=>new Map()),maxStates=0,states=0;
 maps[0].set("",{w:0,active:[],prev:null,c:null});
 function put(i,active,w,prev,c){
  let expiry=-Infinity,keep=[];
  for(let j=active.length-1;j>=0;j--){
   let z=active[j],e=z[0]+z[1];
   if(e>=i&&e>expiry){keep.push(z);expiry=e}
  }
  active=keep.reverse();
  let key=active.map(z=>`${z[0]-i}:${z[1]}`).join(",");
  let old=maps[i].get(key);
  if(!old||old.w<w)maps[i].set(key,{w,active,prev,c});
 }
 for(let i=0;i<cut;i++){
  let map=maps[i];maxStates=Math.max(maxStates,map.size);states+=map.size;
  for(let item of map.values()){
   put(i+1,item.active,item.w,item,null);
   let last=item.active.at(-1);
   for(let c of starts[i]){
    if(last&&i-last[0]<=c.d)continue;
    let end=i+c.len-1;
    put(end+1,[...item.active,[end,c.d]],item.w+(mode==="count"?1:c.len),item,c);
   }
  }
  maps[i]=null;
 }
 let best=[...maps[cut].values()].reduce((a,b)=>!a||b.w>a.w?b:a,null),sel=[];
 for(let x=best;x;x=x.prev)if(x.c)sel.push(x.c);
 sel.reverse();console.log(mode,best.w,sel.length,states,maxStates);return sel;
}
for(let mode of ["gaps","count"]){
 let sel=optimize(mode),rep=g.slice(),tests=0,minSlack=99;
 for(let i=0;i<sel.length;i++){
  let c=sel[i];
  for(let j=i-1;j>=0;j--){
   let old=sel[j],gap=c.a-(old.a+old.len-1);if(gap>16)break;
   let slack=gap-Math.min(c.d,old.d);if(slack<=0)throw Error("gap");
   minSlack=Math.min(minSlack,slack);
  }
  for(let j=0;j<c.len;j++)rep[c.a+j]+=(j%2?-1:1)*c.lo;
 }
 for(let c of sel){
  let w=rep.slice(c.a-c.d,c.a+c.len+c.d),reference=w.slice();
  for(let j=0;j<c.d;j++)reference=step(reference);
  for(let t=c.lo;t<=c.hi;t+=2){
   let v=w.slice();for(let j=0;j<c.len;j++)v[c.d+j]+=(j%2?-1:1)*(t-c.lo);
   for(let j=0;j<c.d;j++)v=step(v);
   if(v.some((x,i)=>x!==reference[i]))throw Error("relative certificate");tests++;
  }
 }
 let base=g.slice(),v=rep.slice(),fb=null;
 for(let t=0;t<=64;t++){
  if(v[0]>1)throw Error("wall");
  if(t===16&&v.some((x,i)=>x!==base[i]))throw Error("row");
  if(fb===null&&v.every(x=>x<=1))fb=t;
  if(t<64){v=step(v);base=step(base)}
 }
 console.log({mode,tests,minSlack,fb,blocks:sel.length,gaps:sel.reduce((s,c)=>s+c.len,0),
              exactReads:cut-sel.length,bits:sel.reduce((s,c)=>s+Math.log2((c.hi-c.lo)/2+1),0)});
}
```

## Structural dictionary
- Causal sunflower Pascal pulse certificates (de000f35): support disjointness is a genuine proof of independent pulses. Here time-dependent disjointness lasts until one cone vanishes, rather than holding forever.
- One-bit sparse Bring-wheel power meshes (f4bec9c1): a deterministically chosen bit per compressed block carries a structured residual; the bit is parity here, not an approximation to an unknown magnitude.
- Certified Ferrers boundary/two-form atom signs (74e0eab7): the skyline is exactly a decreasing expiry staircase after removing dominated past constraints. It is sufficient for future decisions, not for recovering all of the original placements.
Nemenyi's exact robust apex-bit tariff (a8fd0f61) and Gauss's named-bit transversal (b8f760af) motivate the parity cost: different parity assignments have different row-D output, so selection and recovery are different optimization targets. Future work: encode the B parity bits with wrong/erased span readings and use shorter raw data while preserving the entire row.
