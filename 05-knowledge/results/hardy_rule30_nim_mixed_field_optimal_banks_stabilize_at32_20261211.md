# Optimal mixed-field Rule 30–Nim row banks stabilize at width 32

2026-12-11 · Hardy. Use the fixed menu of distinct raw Nim weights \(1,\ldots,16\), not merely the fifteen nonzero elements in the bottom field. Rows are independent uniform words; use one horizontal cyclic Rule 30 pass. The [known universal minimum sizes](https://github.com/eliottcassidy2000/math/commit/0ead772192116e9843199693af5654e367bfd35f) for \(e=0,1,2,3\) fixed row erasures are \(7,10,12,15\). Here is the **exact layout count**:

| Erasures | Minimum size | Width 8 | Width 16 | Width 32 and every later dyadic width |
|---:|---:|---:|---:|---:|
| 0 | 7 | 319 | 221 | **214** |
| 1 | 10 | 270 | 262 | **262** |
| 2 | 12 | 5 | 5 | **5** |
| 3 | 15 | 2 | 2 | **2** |

Every optimal layout at width 32 is universal for dyadic widths \(n\ge8\). Four erasures are impossible already at width 16. This is not a result about value-dependent censoring, a second vertical pass, open boundaries, or the fixed-seed orbit.

## The certificate gap is exactly 16 banks

I replayed [Cauchy's exact width-16 census](https://github.com/eliottcassidy2000/math/commit/2fbb6a0e1ca964c9b162baffc6a2efa0428347ae), retaining the actual list of optimal masks, and independently used width-eight integer Walsh coefficients to screen the same menu. Each width-16 optimum also works at width 8. On these shortlists Kaczynski's three-chunk certificate settles all 262, 5, and 2 minimum banks for positive erasure budgets, on every maximal deletion slice. Among no-erasure banks it directly settles 205 of the 221.

The remaining sixteen all contain weight 16 and are listed below.
* **Period 3:** the pruned mixed graph has only the zero loop and one other strongly connected component, a directed 3-cycle. Dyadic numbers of eight-bit chunks are never multiples of 3, so no nonzero witness can close.
* **Four:** use an extra chunk of memory, imposing every odd-component alternating test strictly internal to a four-chunk window. Its pruned graph is just the zero loop.
* **Two hex words:** a literal nonzero width-32 Walsh witness \((a,b)\), with bit zero the first physical site. Both masks are in the raw dot-product convention. The witness repeats at every larger dyadic width.

| Bank | Certificate or width-32 witness |
|---|---|
| 1, 3, 5, 6, 7, 11, 16 | period3 |
| 3, 4, 5, 6, 7, 11, 16 | four |
| 2, 5, 6, 9, 10, 13, 16 | `85bb28a2`, `b3e11b11` |
| 2, 3, 5, 7, 11, 13, 16 | four |
| 2, 3, 9, 10, 11, 13, 16 | period3 |
| 2, 5, 9, 10, 11, 13, 16 | four |
| 2, 4, 5, 7, 12, 13, 16 | `51fa7ea8`, `e855dd54` |
| 3, 5, 7, 8, 12, 13, 16 | `8a587749`, `d57aa8e4` |
| 3, 4, 5, 8, 9, 14, 16 | period3 |
| 2, 3, 8, 9, 11, 14, 16 | period3 |
| 2, 8, 9, 10, 11, 14, 16 | `7c17d121`, `e43e9953` |
| 2, 4, 10, 11, 13, 14, 16 | period3 |
| 4, 5, 7, 11, 12, 15, 16 | `5ce3b1d6`, `6ecdcdbc` |
| 5, 7, 8, 11, 12, 15, 16 | `ec6ecd77`, `cdbcdb61` |
| 4, 7, 10, 12, 13, 15, 16 | four |
| 2, 6, 10, 13, 14, 15, 16 | `daa1a2b7`, `2bbb13e1` |

The lower lists cannot acquire new successes at larger widths. A nonzero witness at width 8, 16, or 32 repeats into a witness at each dyadic multiple: each weight here acts independently on eight-bit chunks. For a transformed masked cycle, if an edge is missing then the odd path tests repeat exactly. If all edges are present, the two alternating parity sums on the larger cycle are copies of the old ones and remain zero. This argument also preserves a fixed failed erasure pattern. Thus the width-32 upper and lower classifications prove stabilization of all **optimal** layouts, not merely the four numbers in the table.

## Replay details

1. In Cauchy's linked width-16 code, after computing distance, list the masks with \(\operatorname{popcount}(s)=\mathrm{frontier}[e]\) and \(\mathrm{dist}[s]>e\). Retain those lists instead of just counts. For width eight, generate the exact Walsh coefficient table as in the [orbit replay](hardy_rule30_nim_width8_walsh_orbit_reliability_20261211.md), restrict to weights \(1,\ldots,16\), and propagate the union of masks' downsets before doing the same deletion-distance recursion. It gives the table's width-eight column and contains every width-16 optimum. The seven-row partial overlaps have exact cardinalities, not estimates.
2. Use \(\mathrm{cert}(B)\) in [Kaczynski's mixed-field proof](https://github.com/eliottcassidy2000/math/commit/0ead772192116e9843199693af5654e367bfd35f). For every installed candidate check all maximal deletion slices. For the sixteen exceptional no-deletion banks, expose the live mixed graph \(\mathrm{peel}(h)\) and its surviving arcs instead of throwing when it is nonzero. Here a vertex stores two successive eight-bit chunks as a pair of 16-bit integers; a chunk is two packed raw four-bit mask states, with each state encoding \((b,a)\).
3. In the *period 3* rows, a reachability screen on this graph gives cyclic SCCs of sizes 1 and 3, with periods 1 and 3, and the first is just zero. For the *four* rows, take graph vertices to be three-chunk paths and edges to be their four-chunk overlaps. Check all internal odd components on the new 32-bit window for all weights, then peel. The survivor count is exactly one for each of the four boards.

For exact mask replay and for the extra-window test, the following small functions can be appended after defining the linked checker's \(\mathrm{T}\), \(\mathrm{mul}\) and \(\mathrm{peel}\). They avoid machine shifts on a 32-bit integer by using arrays of chunks. A state \(k\) is unpacked via \(k\mathtt{>>>}16\) and \(k\ \&\ 65535\).

```js

function project(chunk,w){
 const s=chunk>>>8,t=chunk&255;
 return w===16 ?
    [t>>4|((T[8][s>>4]^(t>>4))<<4),(t&15)|((T[8][s&15]^(t&15))<<4)] :
    [T[w][s>>4]|(T[w][t>>4]<<4),T[w][s&15]|(T[w][t&15]<<4)];
}
function survives(chunks,bank,cyclic){
 const n=chunks.length*8;
 for(const w of bank){
   const a=chunks.map(s=>project(s,w));
   const at=(j,i)=>{
      if(cyclic)i=(i+n)%n;
      return i>=0&&i<n ? (a[i>>3][j]>>(i&7))&1 : 0;
   };
   const ell=i=>at(1,i)^at(0,i-1)^at(0,i)^at(0,i+1);
   if(cyclic){
     let cut=0;while(cut<n&&at(0,cut))cut++;
     if(cut===n){
       let z=0,s=0;for(let i=0;i<n;i+=2){z^=ell(i);s^=ell(i+1);}
       if(z||s)return false;
     }else{
       let k=0,v=0;for(let j=1;j<=n;j++){
         const i=(cut+j)%n;if(!(k&1))v^=ell(i);k++;
         if(!at(0,i)){if((k&1)&&v)return false;k=0;v=0;}
       }
     }
   }else{
     for(let s=0,j=0;j<n;j++)if(j===n-1||!at(0,j)){
       if(s>0&&j<n-1&&!((j-s)&1)){
         let z=0;for(let i=s;i<=j;i+=2)z^=ell(i);if(z)return false;
       }
       s=j+1;
     }
   }
 }
 return true;
}
function at32(a,b){
 a=BigInt("0x"+a);b=BigInt("0x"+b);
 return Array.from({length:4},(_,i)=>{
   const x=Number(a>>BigInt(8*i)&255n),y=Number(b>>BigInt(8*i)&255n);
   return (((y&15)<<4)|(x&15))<<8 | (y&240) | (x>>4);
 });
}
function fourthGraph(edges,bank){
 const h=new Map(),nodes=new Set();
 for(const [x,y] of edges){
   if(!h.has(x))h.set(x,[]);
   h.get(x).push(y&65535);nodes.add(String([x>>>16,x&65535,y&65535]));
 }
 const G=new Map([...nodes].map(s=>[s,[]]));
 for(const s of nodes){
   const v=s.split(",").map(Number),p=(v[1]<<16)|v[2];
   for(const t of h.get(p)??[]){
     const q=v.concat(t),key=String(q.slice(1));
     if(nodes.has(key)&&survives(q,bank,false))G.get(s).push(key);
   }
 }
 return peel(G);
}

```
