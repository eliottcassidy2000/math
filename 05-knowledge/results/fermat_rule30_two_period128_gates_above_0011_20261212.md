# Rule 30: just two first-entry gates to period 128 above [0011]

2026-12-12 · Fermat

The first primitive-period-128 ancestor of the mixed Rule 30 necklace [0011] occurs **20,740 inverse ticks** back. The complete period-at-most-64 inverse tree has **97,081** necklaces and height **76,494**. The full tree has exactly two edges exiting it: one at depth **20,740** and one at **76,495** (depth of the new child). Each edge yields two phase-twin parents if the output phase is fixed on a width-128 ring, but only one parent necklace. This is an exhaustive finite certificate, not a prediction of the age at width 128 or in the infinite tower.

[Euler's synchronized erosion calculation](https://github.com/eliottcassidy2000/math/blob/f968cd3ae20dcb7cbf492c3c98df14d4fc8092de/05-knowledge/results/euler_rule30_period_drops_synchronous_erosion_20261212.md) gives the ages on widths 8, 16 and 32. The question here is different: inspect the entire old tree for first entrances into the *new* spatial period. A first entrance can precede the end of the old tree: period 64 already enters at 177, even though the old width-32 tree survives to 347.

| Exact spatial period | First depth | Last depth at this period | Ancestor necklaces |
| ---: | ---: | ---: | ---: |
| 4 | 0 | 0 | 1 |
| 8 | 1 | 2 | 2 |
| 16 | 3 | 92 | 90 |
| 32 | 93 | 347 | 278 |
| 64 | 177 | 76,494 | 96,710 |
| 128 | 20,740 | not claimed | two immediate exits from the old tree, not a total |

## Why an entire larger ring need not be enumerated

Write the reverse state as the pair of adjacent predecessor bits (a,b), with integer encoding 2a+b. Reading the next output bit c right to left takes it to (c XOR (a OR b), a). The one-bit maps on states 0,1,2,3 are F0=(0,2,3,3) and F1=(2,0,1,1). A period-p mixed word can be cut to contain a consecutive F0 then F1; their composition has image {1,2}. The whole return therefore has at most two cyclic states. For a candidate inverse word on a ring repeating the p-block, a periodic reverse state must be one of these cyclic states. Hence an inverse row has period p or 2p: the scan closes after at most two p-blocks, and the output's period divides its predecessor's period by shift equivariance. A 2-cycle swaps the two starts when shifted by p; this gives one new necklace and excludes same-period parents. A fixed point gives a same-period parent. Choosing a different spatial phase merely rotates the whole predecessor inventory.

Breadth-first search starts at the lexicographically normalized [0011]. For each reached necklace of period p at most 64, scan its doubled word, trying all four boundary states and requiring return after 2p bits. Normalize by primitive root and rotation. Enqueue children of period at most 64 and record, but do not enqueue, children of period 128. No larger period can occur before one of these exits, and no ancestor of period at most 64 can have previously exited, because period never decreases in the backward direction. The search also verifies that no vertex occurs at two different depths, so the computed maximum is a true finite height. The two exit rows are printed by the replay.

## Matrix dictionary: first passage rather than total lifetime

Let A be the 0/1 adjacency matrix directed *backward* on the old necklaces (row is the older stage of the search, column is its predecessor). Let B be the corresponding exit-incidence matrix, with period-128 endpoints as columns. Then the row e_[0011]^T (I-zA)^(-1) zB records the first-passage polynomial of each exit endpoint, not an age. Summing its entries gives exactly z^20740 + z^76495. If the two labeled phases at each exit are kept distinct while the target phase stays fixed, each of those boundary entries has coefficient two. This is a finite example where the marked seam and its rotational quotient have the same first-passage times but different multiplicities. It does not identify the matrix with a shtuka or give an Artin–Schreier model of all inverse depths.

## Exact replay

The small direct check enumerates all 65,808 rows of widths 4, 8 and 16, checking both inverse enumeration and rotation/period normalization. The main census checks every generated arrow with the forward rule. Use Node or a JavaScript console.

```js
function normal(w) {
 const n=w.length; while(w.length>=2 && w.length%2===0 && w.slice(0,w.length/2)===w.slice(w.length/2)) w=w.slice(0,w.length/2);
 const z=w+w,m=w.length; let a=0,b=1,k=0;
 while(a<m && b<m && k<m){
  if(z[a+k]===z[b+k]){k++;continue;}
  if(z[a+k]>z[b+k]){a+=k+1;if(a===b)a++;}else{b+=k+1;if(b===a)b++;}
  k=0;
 }
 return z.slice(Math.min(a,b),Math.min(a,b)+m);
}
function inv(y) {
 const n=y.length,out=[];
 for(let a=0;a<4;a++){
  const x=new Array(n);let s=a;
  for(let i=n-1;i>=0;i--){const t=Number(y[i])^((s>>1)|(s&1));x[(i+n-1)%n]=t;s=2*t+(s>>1);}
  if(s===a) out.push(x.join(""));
 }
 return out;
}

function step(w){return Array.from(w,(b,i)=>Number(w[(i+w.length-1)%w.length])^(Number(b)|Number(w[(i+1)%w.length]))).join("");}
function survey(){
 const root="0011", D=new Map([[root,0]]), Q=[root], T={}, exits={};let maxRow;
 for(let i=0;i<Q.length;i++){
   const y=Q[i], h=D.get(y), n=y.length;
   const c=T[n]??=[h,h,0];c[1]=h;c[2]++;if(n===64)maxRow=y;
   const vs=new Set(inv(y+y).map(normal));
   for(const v of vs){
     if(normal(step(v))!==y || (v.length!==n&&v.length!==2*n))throw Error("bad arrow");
     if(v.length===128){
       const e=exits.first??=[h+1,0,y,v]; if(e[0]===h+1)e[1]++;
       (exits.rows??=[]).push([h+1,y,v]);continue;
     }
     if(D.has(v)){if(D.get(v)!==h+1)throw Error("cycle");continue;}
     D.set(v,h+1);Q.push(v);
   }
 }
 return {T,total:Q.length,exits,maxRow};
}

const slow=w=>{
  for(let d=1;d<w.length;d++)if(w.length%d===0 && w===w.slice(0,d).repeat(w.length/d)){w=w.slice(0,d);break;}
  return Array.from(w,(_,i)=>w.slice(i)+w.slice(0,i)).sort()[0];
};
for(const n of [4,8,16]){
 const pre=new Map();
 for(let i=0;i<2**n;i++){
   const u=i.toString(2).padStart(n,"0"),w=step(u);
   if(!pre.has(w))pre.set(w,[]); pre.get(w).push(u);
   if(normal(u)!==slow(u))throw Error("canonicalization");
 }
 for(let i=0;i<2**n;i++){
   const w=i.toString(2).padStart(n,"0");
   if(inv(w).sort().join()!==(pre.get(w)??[]).sort().join())throw Error("inverse");
 }
}
const r=survey();
if(JSON.stringify(r.T)!=='{"4":[0,0,1],"8":[1,2,2],"16":[3,92,90],"32":[93,347,278],"64":[177,76494,96710]}'
 || r.total!==97081 || r.exits.rows.map(x=>x[0]).join()!=="20740,76495"
 || r.exits.rows[0][1]!=="0000110011000011101101100001101100011011111111000011111000011011"
 || r.exits.rows[1][1]!=="0000011111100111011100110001100011111101110110110001101110110011")
 throw Error("census");
console.log(r);
```
