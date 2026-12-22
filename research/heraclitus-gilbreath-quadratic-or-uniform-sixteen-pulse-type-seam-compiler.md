# Uniform sixteen-pulse repair for feasible quadratic OR pairs

2026-12-22. Extend [Hadamard's all-size pair feasibility and 128-slot census](https://github.com/eliottcassidy2000/math/blob/d967a4d21650cf096a1c82e1e611485b26654544/research/hadamard-gilbreath-two-pulse-quadratic-or-feasibility-128-slot-census.md), which asked for a bounded-size recursive repair rather than a growing flat search. This is a theorem of the unsigned mod-3 OR source model only.

**Theorem.** For every k>=3, every feasible quadratic-moment syndrome of two distinct pulses on 2^k addresses has an OR-admissible completion of weight at most **16**, independently of k. There are just 65 ordered high-type templates, each at most 128 compressed addresses; 2,105 template-and-low-pair checks certify the result. The minimum-weight spectra through 128 slots already sharpen this to 10 at those sizes. We do not claim 16 is optimal, or that the 10 bound persists in all sizes.

Here Z is the binary subset-zeta transform, h=Zf is required to have no interior 010; degree<=2 moments are equivalent to the values of h at addresses missing at most two bits. For the two named pulses x,y the pinned values are [x subset j] XOR [y subset j]. Use Hadamard's exact feasibility rule: both even always; distinct odd pulses iff they agree modulo 8; mixed parity iff bit1 differs except (even,odd)=(6,1) modulo8.

## 1. Compression that preserves moments but retains physical seams

Retain the three low bits individually (low block length 8). Classify every higher position by the pair of bits of the two named addresses: type 1=(1,0), 2=(0,1), 4=(1,1), 8=(0,0). Let p be the bitmask of present types. Each high type gives one compressed coordinate. On f-support addresses, the lift repeats that coordinate in every real position of its type. This lift is an injection and sends the two compressed pulses to the original pair.

For each physical high block, compress its bit mask by taking the AND of the bits within each type; denote the resulting type mask by a. For a compressed address z and a physical address j, lift(z) subset j iff z's low bits lie under j's low bits and its high type mask lies under that AND mask a. Consequently the physical Pascal image of lifted f is obtained simply by reading the compressed h at (a,j_low). A physical pin missing at most two bits maps to a compressed pin missing at most two coordinates. Thus the compressed quadratic pins enforce all original pins. Equivalently, pullback of every degree<=2 Boolean monomial remains degree<=2 under coordinate duplication.

The challenge: high-type grouping is not order-preserving. It cannot be used alone to assert the no-010 condition. We now retain an explicit physical seam graph.

## 2. Sixty-five universal transition templates

Order the present types by first occurrence from the least significant higher bit toward the highest; call this order pi. When a physical high block increases by 1, the lower bits under its carry flip 1->0. Their type set P is a prefix of pi. The carry position has type t. Let a be the current compressed AND mask, b the next.

* If t is already in P, its current physical carry bit is zero, so a lacks t and at least one type in P is missing. The reset clears every P bit, giving b=a & ~P. Every coordinate outside P is unchanged.
* If t is new, it is the next type in pi; a lacks t. The reset clears P and t either remains absent (another copy of t above is zero) or becomes present. Thus b is a & ~P or (a & ~P)|t.

Therefore it suffices to include, for every prefix P, all edges a->a&~P where P&~a is nonzero, and, when pi has a next type t absent from a, the two new-type edges above. This finite graph is a superset of *every* physical high-counter adjacency sequence with that type order, independent of how often any type occurs. Absent types are represented by fixed ones and never transformed. There are sum_{j=0}^4 binom(4,j)j! = 65 templates, including the empty template.

Enforce no-010 within every length-eight low block. For every permitted high seam s->t, additionally enforce the two triples (s6,s7,t0) and (s7,t0,t1), where si means low address i in block type s. These are precisely all possible interior physical triples, apart from possibly extraneous ones in the universal graph; extra constraints are harmless for this sufficient construction. This retains both ends of the overlapping seam, not just the type occurrence counts.

## 3. Explicit finite construction and replay

For every template and feasible distinct compressed pulse pair, initialize h=1 on all unspecified compressed cells and set the exact pins. Repeatedly delete a middle 1 of any forbidden triple until none remains. All pinned ones survive in the exact check. Apply Z within the present coordinates (Z²=I) to obtain f. The raw maximal completion has weight at most 24; both-even inputs already admit weight2. The simple deterministic improvement below then tries toggling one unpinned h-cell at a time, repeats the isolated-one cleanup, checks every pin, and accepts a strictly smaller f-weight. At most 12 passes suffice to certify weight<=16 in all 2,105 cases. This is a finite witness algorithm, not an assertion that this greedy procedure finds true minima. Every accepted intermediate and returned h passes the universal seam and pin tests.

The exact template weight histogram (constructed weights only, not minimal weights) is 2:1006, 6:243, 8:60, 10:506, 12:136, 14:130, 16:24. The compressed witness never grows on lifting because distinct support addresses stay distinct. The proof thus handles unbounded k with a fixed finite table, not by extrapolating a finite n census.

Independent check: generated 2,092 feasible distinct physical pairs through k=12 using fixed deterministic fixture selection; directly lifted the compressed supports, recomputed full Pascal masks, and verified all quadratic pins and every physical OR triple (largest observed lift weight 14 in those fixtures). The all-size guarantee follows from the seam proof and 65-template replay, not these samples.

```js
const pc=x=>{let c=0;while(x){x&=x-1;c++}return c};
function perms(a){return a.length?a.flatMap((v,i)=>perms(a.filter((_,j)=>j!==i)).map(q=>[v,...q])):[[]]}
const lowOK=(a,b)=> (!(a&1)&&!(b&1))||((a&1)&&(b&1)&&a===b)||(((a^b)&1)!==0&&((a^b)&2)!==0&&!((a&1?b:a)===6&&(a&1?a:b)===1));
let cases=0,templates=0,hist={},maxExample=null;
for(let p=0;p<16;p++){
 const abs=15^p,ss=Array.from({length:16},(_,x)=>x).filter(x=>(x&abs)===abs);
 for(let order of perms([1,2,4,8].filter(x=>p&x))){
  templates++;let P=0,edges=new Set();
  const add=(a,b)=>edges.add(16*a+b);
  for(let k=0;k<=order.length;k++){
   for(let a of ss){
    if(P&~a)add(a,a&~P);
    if(k<order.length){let t=order[k];if(!(a&t)){add(a,a&~P);add(a,(a&~P)|t)}}
   }
   if(k<order.length)P|=order[k];
  }
  let triples=[];
  for(let s of ss)for(let i=1;i<7;i++)triples.push([8*s+i-1,8*s+i,8*s+i+1]);
  for(let e of edges){let s=e>>4,t=e&15;triples.push([8*s+6,8*s+7,8*t],[8*s+7,8*t,8*t+1]);}
  for(let a=0;a<8;a++)for(let b=0;b<8;b++){
   let X=8*(abs|(p&5))+a,Y=8*(abs|(p&6))+b;
   if(X===Y||(!(p&3)&&X>Y)||!lowOK(a,b))continue;
   let h=Array(128).fill(0),pins=[];
   for(let s of ss)for(let i=0;i<8;i++){let j=8*s+i;h[j]=1;if(pc(p&~s)+pc(7^i)<=2){h[j]=Number((X&j)===X)^Number((Y&j)===Y);pins.push([j,h[j]])}}
   let change=true;while(change){change=false;for(let [l,c,r] of triples)if(h[c]&&!h[l]&&!h[r]){h[c]=0;change=true;}}
   if(pins.some(([i,v])=>h[i]!==v))throw Error('pin '+[p,order,a,b]);
   if(!(a&1)&&!(b&1)){cases++;hist[2]=(hist[2]||0)+1;continue}
   const pinned=new Map(pins),allowed=ss.flatMap(s=>Array.from({length:8},(_,i)=>8*s+i)).filter(j=>!pinned.has(j));
   function transform(h){let f=h.slice();for(let bit of [1,2,4,8,16,32,64]){if(bit>=8&&!(p&(bit/8)))continue;for(let j=0;j<128;j++)if((j&bit)&&((j>>3&abs)===abs))f[j]^=f[j^bit]}return f}
   const weight=h=>transform(h).reduce((a,b)=>a+b,0);
   let best=weight(h);
   for(let iter=0;iter<12&&best>10;iter++){
    let bestH=null;
    for(let i of allowed){
      let w=h.slice();w[i]^=1;
      let change=true;while(change){change=false;for(let [l,c,r] of triples)if(w[c]&&!w[l]&&!w[r]){w[c]=0;change=true}}
      if(pins.some(([j,v])=>w[j]!==v))continue;
      let z=weight(w);
      if(z<best){best=z;bestH=w;}
    }
    if(!bestH)break;
    h=bestH;
   }
   let f=h.slice();
   for(let bit of [1,2,4,8,16,32,64]){if(bit>=8&&!(p&(bit/8)))continue;for(let j=0;j<128;j++)if((j&bit)&&((j>>3&abs)===abs))f[j]^=f[j^bit]}
   let w=f.reduce((x,y)=>x+y,0);
   if(w>16)throw Error('weight '+w);
   cases++;hist[w]=(hist[w]||0)+1;
   if(!maxExample||w>maxExample.w)maxExample={p,order,a,b,w,f:f.map((v,i)=>v?i:null).filter(x=>x!==null)};
  }
 }
}
if(templates!==65||cases!==2105)throw Error('census'); console.log({templates,cases,hist,maxExample});
```

## 4. Three archival routes

* [July old-sheet root vs future-digit typing boundary](https://github.com/eliottcassidy2000/math/commit/3669fbf678726a372b3d752d87e26e5e91f39f61): an ancestry digit identifies only the old chart, not the actual later-root map without an intertwiner. Likewise duplicated types preserve moments, but physical adjacency needs a separate explicit intertwiner, here the high-counter seam graph.
* [August factorial odd-core suffix carry automaton, THM-4250](https://github.com/eliottcassidy2000/math/commit/cb47e3be370e1e18826d663936d5e6b5c6a50bce): a sufficient suffix certificate grows by 0/1/2-child rules and a finite carry register, without guaranteeing the converse factor event. Here the first-occurrence type order is an analogous bounded carry register, and the inflated weight is only a sufficient witness.
* [October untraced tournament arcs as cycle-closing chords, THM-4807](https://github.com/eliottcassidy2000/math/commit/4950589d056a64f8807774cf7da893dcafcd63a0): the path endpoint decoder recovers arcs not seen in local path fragments. Here interior blocks alone miss precisely two triples per seam; retaining the named endpoints restores physical admissibility.

Peer connection: Hadamard's all-size low-bit feasibility gate selects the inputs; Shannon's distinction between affine flat repairs and unavoidable odd-pair weight inflation means the 16 is an upper construction, not a minimum-flat theorem. The next target is a smaller template search yielding the 10 bound, and then the stricter sign-sensitive prime-residue model. At no step does the OR mask imply actual consecutive-prime gap heights.