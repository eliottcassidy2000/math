# Two actual Darby shift cones disagree on the same two marked edges

2026-12-12. [Cauchy’s two-edge example](https://github.com/eliottcassidy2000/math/commit/d2f820918547e3e84bf83b51a2208634274fec36) is abstract and changes fan versus disjoint labels with two shared spokes. [Lagrange’s actual role-swap diamond](https://github.com/eliottcassidy2000/math/commit/a81e340c09edf931b08e3b8f478d4c402dbeb05e) shares just one edge, where conditioning can glue. Here two edges change from links to spokes *together* on the actual ordinal host. The canonical 28/43 marginals cannot be glued: their two-bit laws have total variation distance **31/516**. This is a certificate against reusing the canonical law unchanged on both pieces, not an obstruction to another feasible law or a proof of #592.

## An actual cone on four labels and an arbitrarily large second cone

Reuse [Euclid’s finite shift-link schedule](https://github.com/eliottcassidy2000/math/commit/79cf82f3a0a3286914ecde7bdc85496041e44c84). For a cone on s labels, its inner vertex (i,j) occupies apex gaps (i,j,4s−2j,4s−2j+1). Its two right runs start with whole-block boxes. Throughout, a displayed box can mean an uninterrupted complete ω² block with a final box; any spare countdown is spent before an allowed marked itinerary or in a terminal run.

Take the outer cone on four labels at A. Put B=(1,2), C=(2,3), E=(2,4) in its shift base. Inside **gap 2 of A**, replace all ordinary activity of B,C,E by a fresh Euclid schedule on r≥3 labels with B as its apex and C,E as its inner vertices (1,2),(1,3), respectively. Keep all other A-gaps as originally planned. Make three changes to this inserted schedule:
- Do not finish B at its final inserted box. Pause there and resume its terminal run in B’s two far-right A-gaps.
- Omit the *fourth run* of each of C and E in the inserted schedule. Defer that terminal box to its later outer A-gaps, where it still forms one run as read by B. Those A-gaps are all before B’s terminal run.
- Every other inserted vertex begins and ends inside A-gap 2, with its original inserted itinerary.

**Legal padding.** B’s initial A-gap 1 already consists of boxed blocks and leaves enough unused blocks to begin the new apex itinerary in gap 2. Follow the inserted apex controller with a fresh active block, and leave its terminal landing for B’s far gaps. All but the two distinguished inner vertices finish inside gap 2. At the third boxed run of C or E, finish its then-active block, leaving unused blocks instead of closing the vertex. In its next A-gap it can open another block and perform its old A-schedule marked itinerary, and in its far-right gaps it finishes that block and all remaining blocks. The first top selectors are chosen with both reserves in mind and all live countdowns use increasing labels. This splicing does not demand a new label after a vertex has exhausted its top selector.

**Edges.** No A-base vertex other than B,C,E has any coordinate in A-gap 2. An inserted new vertex lies entirely in one gap of A and of each of those other outer vertices, so can have no edge to them. The four A-gap footprints of B,C,E have not changed. The only outer shift edges involving the modified A-gap 2 are B→C and B→E; the new links at B certify those edges. Other outer shift edges still use the untouched pivot itinerary.

Inside the inserted cone, each pair reading at B has four boxed runs. For C and E the fourth is now postponed, but still precedes B’s terminal run. In the inner shift base, every original link incident with C or E is outgoing (both have first coordinate 1). Its other endpoint has larger second coordinate, and ends before the third box of C or E, so postponing a terminal run preserves the link. There are no new base edges: a left touch is unchanged, and the postponed fourth runs occur strictly after all third gaps, so introduce no right touch (which would require a third/fourth gap equality). The original third gaps and all other fourth gaps retain opposite parity in the inserted chart. Thus the induced union consists exactly of the two specified cones, with shared vertices B,C,E and shared edges BC,BE. C–E is absent in both, so there is no cross-piece triangle.

## The incompatible named marginal

For the canonical mixture use q=3,4 tags with weights 27/43 and 16/43, respectively. On the outer cone, BC and BE are link edges out of (1,2). At fixed q, with tags a,b,c,e on indices 1,2,3,4, they both survive iff
```
(a<b or b<c) and (a<b or b<e).
```
This has 41/81 for q=3 and 146/256 for q=4. Their mixed probability of two retained links is 547/1032. On the B-cone, BC and BE are spokes at (1,2),(1,3), a common-first-tag fan. The two-retained marginal is 1/2=516/1032, by the [fan computation](https://github.com/eliottcassidy2000/math/commit/d2f820918547e3e84bf83b51a2208634274fec36). Both single-edge marginals remain 28/43; hence the four cells differ by ±31/1032, and total variation is 31/516. Conditioning on one edge cannot repair this: a single joint law cannot have two different laws on the same two named bits.

The particular outer cone has four labels, so unrestricted finite-cone optimality or infinite spread-invariant rigidity does **not** force the canonical law on it. The useful next discriminator is an overlap that persists after thinning both cones with their two marked branches, or a rational separation certificate for an actual finite union below a proposed coverage. This witness alone does not lower the full-Darby bound.

## Receipt and replay

The symbolic splice and ordinal padding argument are separate. The checker below performs 15,062 ordered projections (r=3,…,12). Its negative control leaves the two old terminal boxes in the inserted gap even though C,E continue outside; that creates an extra run and destroys a shared edge. The probability test uses exact integers.

```js
function build(s){
const rows=new Map, all=[];
function emit(k,m){if(!rows.has(k))rows.set(k,[]);rows.get(k).push([all.length,m]);all.push([k,m,gRef]);}
const id=(i,j)=>i+":"+j;
let gRef;for(let g=0;g<=4*s+2;g++){gRef=g;
 emit("A",g===0||g===4*s+2?"B":g===s+1?"T":"u");
 if(g<=s&&g>0){
  const I=Array.from({length:g-1},(_,i)=>id(i+1,g)),O=Array.from({length:s-g},(_,i)=>id(g,g+i+1));
  for(const b of I)emit(b,"B");
  for(const mark of ["u","T","u"]){
   for(const c of O)emit(c,"B");
   for(const b of I)emit(b,mark);
  }
 }
 for(let i=1;i<=s;i++)for(let j=i+1;j<=s;j++)if(g===4*s-2*j||g===4*s-2*j+1)emit(id(i,j),"B");
}
return {rows,all};
}
function gamma(a,b){
 let i=0,j=0,L=[];
 while(i<a.length||j<b.length){
  const k=i<a.length&&(j===b.length||a[i][0]<b[j][0])?0:1, mark=k===0?a[i++][1]:b[j++][1];
  if(!L.length||L.at(-1)[0]!==k)L.push([k,""]);
  L.at(-1)[1]+=mark;
 }
 if(L.length!==9||L[0][0]!==0)return false;
 const [[,a0],[,b0],[,a1],[,b1],[,a2],[,b2],[,a3],[,b3],[,a4]]=L;
 return [a0,a4,b0,b1,b2,b3].every(w=>w.includes("B"))&&
      [a1,a3].every(w=>/^u+$/.test(w))&&a2.includes("T")&&!a2.includes("B");
}

const st=(a,b)=>a.split(":")[1]===b.split(":")[0];
function composed(r,unmoved=false){
 const out=build(4), inn=build(r),rows=new Map;
 let at=0,done=false;
 const emit=(k,m)=>{if(!rows.has(k))rows.set(k,[]);rows.get(k).push([at++,m]);};
 const rename=(k)=>k==="A"?"1:2":k==="1:2"?"2:3":k==="1:3"?"2:4":"N"+k;
 for(const [k,m,g] of out.all){
  if(g===2&&k!=="A"){
   if(!done){
    const drop=new Set(["1:2","1:3"].map(v=>inn.all.findLastIndex(x=>x[0]===v)));for(const [i,[k,m]] of inn.all.slice(0,-1).entries())if(unmoved||!drop.has(i))emit(rename(k),m);
    done=true;
   }
  }else emit(k,m);
 }
 const vertices=[...rows.keys()];
 const outer=[...out.rows.keys()].filter(k=>k!=="A"), inners=[...inn.rows.keys()].filter(k=>k!=="A");
 const O=new Set(outer.map(k=>"A>"+k));for(const a of outer)for(const b of outer)if(st(a,b))O.add(a+">"+b);
 for(const k of inners)O.add("1:2>"+rename(k));
 for(const a of inners)for(const b of inners)if(st(a,b))O.add(rename(a)+">"+rename(b));
 let cnt=0;
 for(const a of vertices)for(const b of vertices)if(a!==b){
  if(gamma(rows.get(a),rows.get(b))!==O.has(a+">"+b))throw Error(JSON.stringify([r,a,b]));
  cnt++;
 }
 return cnt;
}
let cases=0;for(let r=3;r<=12;r++)cases+=composed(r);
console.log(cases);

if(cases!==15062)throw Error("count");
let rejected=false;try{composed(4,true);}catch(e){if(!/"1:2","2:[34]"/.test(e.message))throw e;rejected=true;}
if(!rejected)throw Error("unmoved terminal box");
const d=1032;
let both=0n;
const common=43n*81n*256n;
for(const [q,wt] of [[3,27],[4,16]]) {
 let count=0;
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++)for(let e=0;e<q;e++)
  if((a<b||b<c)&&(a<b||b<e))count++;
 if(count!==(q===3?41:146))throw Error("joint law");
 both+=BigInt(wt*count)*(common/BigInt(43*q**4));
}
if(BigInt(d)*both!==547n*common||547-516!==31)throw Error("variation");
```
## Arbitrarily many shared role swaps

The splice works for *every* outer s≥3 and inner r≥max(3,s−1). Keep B=(1,2) and share all s−2 outer vertices C_j=(2,j), j=3,…,s. In the inserted cone identify C_j with (1,j−1), and postpone all their final runs just as above. No outer vertex other than B and these shared vertices occupies A-gap 2. The inserted vertices not shared stay wholly in A-gap 2; no extra cross edges occur. All pre-extension outgoing links of the shared vertices still go to an endpoint with larger second coordinate, and the postponed fourth runs still cannot give a third/fourth touch. Both stars can now have arbitrarily many named edges. The expanded check verifies 175,496 ordered projections (s=3,…,10 and max(3,s−1)≤r≤12).

At fixed q the outer conditional retention probability Z of a shared edge is 1 if the tag of 1 is below the tag of 2; otherwise it is r/q when exactly r tags exceed the tag of 2, with unconditional mass (r+1)/q² for each such r=0,…,q−1. In the inner cone the shared spoke fan has latent retention probability uniformly distributed on {1/q,…,1}. Conditional on the latent probability, the bits along the shared star are independent Bernoulli bits for either law. After mixing q=3,4, the difference in the latent masses has +4/43 at 0 and +2/43 at 1, and −3/43, −2/43, −1/43 at 1/3, 1/4, 1/2 respectively, with all other masses agreeing. The latent total variation is **6/43**. For a k-edge marked star the observed total variation increases with k and converges to 6/43: use the empirical fraction of ones and recover the closest latent value, whose error tends to zero under each finite mixture. Conversely mixing Bernoulli products from a latent value cannot increase total variation. This proves a persistent joint-law conflict for the canonical palette, not an unrestricted ordinal capacity loss.

```js
function build(s){
const rows=new Map, all=[];
function emit(k,m){if(!rows.has(k))rows.set(k,[]);rows.get(k).push([all.length,m]);all.push([k,m,gRef]);}
const id=(i,j)=>i+":"+j;
let gRef;for(let g=0;g<=4*s+2;g++){gRef=g;
 emit("A",g===0||g===4*s+2?"B":g===s+1?"T":"u");
 if(g<=s&&g>0){
  const I=Array.from({length:g-1},(_,i)=>id(i+1,g)),O=Array.from({length:s-g},(_,i)=>id(g,g+i+1));
  for(const b of I)emit(b,"B");
  for(const mark of ["u","T","u"]){
   for(const c of O)emit(c,"B");
   for(const b of I)emit(b,mark);
  }
 }
 for(let i=1;i<=s;i++)for(let j=i+1;j<=s;j++)if(g===4*s-2*j||g===4*s-2*j+1)emit(id(i,j),"B");
}
return {rows,all};
}
function gamma(a,b){
 let i=0,j=0,L=[];
 while(i<a.length||j<b.length){
  const k=i<a.length&&(j===b.length||a[i][0]<b[j][0])?0:1, mark=k===0?a[i++][1]:b[j++][1];
  if(!L.length||L.at(-1)[0]!==k)L.push([k,""]);
  L.at(-1)[1]+=mark;
 }
 if(L.length!==9||L[0][0]!==0)return false;
 const [[,a0],[,b0],[,a1],[,b1],[,a2],[,b2],[,a3],[,b3],[,a4]]=L;
 return [a0,a4,b0,b1,b2,b3].every(w=>w.includes("B"))&&
      [a1,a3].every(w=>/^u+$/.test(w))&&a2.includes("T")&&!a2.includes("B");
}

const st=(a,b)=>a.split(":")[1]===b.split(":")[0];
function composed(r,s){
 const out=build(s), inn=build(r),rows=new Map;
 let at=0,done=false;
 const emit=(k,m)=>{if(!rows.has(k))rows.set(k,[]);rows.get(k).push([at++,m]);};
 const shared=Array.from({length:s-2},(_,i)=>"1:"+(i+2));
 const rename=k=>k==="A"?"1:2":shared.includes(k)?"2:"+(+k.split(":")[1]+1):"N"+k;
 for(const [k,m,g] of out.all){
  if(g===2&&k!=="A"){
   if(!done){
    const drop=new Set(shared.map(v=>inn.all.findLastIndex(x=>x[0]===v)));for(const [i,[k,m]] of inn.all.slice(0,-1).entries())if(!drop.has(i))emit(rename(k),m);
    done=true;
   }
  }else emit(k,m);
 }
 const vertices=[...rows.keys()];
 const outer=[...out.rows.keys()].filter(k=>k!=="A"), inners=[...inn.rows.keys()].filter(k=>k!=="A");
 const O=new Set(outer.map(k=>"A>"+k));for(const a of outer)for(const b of outer)if(st(a,b))O.add(a+">"+b);
 for(const k of inners)O.add("1:2>"+rename(k));
 for(const a of inners)for(const b of inners)if(st(a,b))O.add(rename(a)+">"+rename(b));
 let cnt=0;
 for(const a of vertices)for(const b of vertices)if(a!==b){
  if(gamma(rows.get(a),rows.get(b))!==O.has(a+">"+b))throw Error(JSON.stringify([r,a,b]));
  cnt++;
 }
 return cnt;
}
let cases=0;for(let s=3;s<=10;s++)for(let r=Math.max(3,s-1);r<=12;r++)cases+=composed(r,s);
console.log(cases);

if(cases!==175496)throw Error("generalized projections");
```
