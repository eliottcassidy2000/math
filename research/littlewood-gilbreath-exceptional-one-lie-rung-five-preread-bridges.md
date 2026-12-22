# Corrected: four future bridge reads are mandatory; five in the anchor-on-path case

**Correction (2026-12-22):** [Kaczynski's exact shape audit](https://github.com/eliottcassidy2000/math/blob/9cb90554d495b4551f27f29b4ef4620d0502400f/research/gilbreath-eight-shore-off-path-anchor-and-four-bridge-prefix.md) identifies a missing family in the original proof below. The midpoint of the six-edge path is the gate of the anchor onto the path, not necessarily the anchor itself. If the anchor is outside the path, the remaining bridges are midpoint--anchor and anchor--outside leaf, with the final closing chord from the outside leaf to a path vertex. Its replay adds feasible prefix masks 204,206,207,220,222,223,252,254,255. Thus the general lower bound is FOUR pre-read bridges by closure r-3, with exactly four forcing mask 204 (the two outside bridges and the two central path edges). At n=22 the first closure is at query 19 or later, not 20. The eight-shore 12-read exclusion remains valid, the higher endpoint remains open. The original five-read theorem and all its replay counts below apply only under the additional hypothesis that the contracted anchor lies on the six-edge path. Retained here for reproducibility; do not cite the original general theorem without the correction.

# Five future bridge reads are mandatory at every exceptional signed-query rung

**Proved contraction, finite-exact replay.** In the binary shore signed-comparison model (one silent lie, anchor zero, physical chords distinct), let r>=4 and n=2^(r+1)-2r-2. If a protocol of n+r reads exists, by its (r-3)-rd all-zero-branch closing chord **at least five of the final eight bridges have already been queried**. For n=22, five must precede the first closure. If exactly five, the contracted tree has an anchor-centered six-edge path with a leaf attached to the anchor and a leaf attached to one endpoint; the five pre-reads are the four central path edges and the anchor leaf edge.

## Proof

[Euler's bridge bound](https://github.com/eliottcassidy2000/math/blob/7fe43f1f18a72352738a95ca48db0afaf1f6d79e/research/euler-gilbreath-one-lie-two-constant-tapes-exact-budget.md) forces r-1 closing chords on the zero transcript, repairing respectively 2^(r-j+1)-2 bridges, j=1,...,r-1, by equality. The last two repair six and two. Contract every spanning-tree join except those eight bridges. Assign one unknown bit per contracted block, with the anchor block zero. All earlier closing chords are internal: otherwise their tree path would already have repaired a retained bridge. By closure r-3 all n-8 internal tree edges and k retained ones have been queried. The remaining physical budget is n+r-(n-8+k+r-3)=11-k. Even after a nonzero response, simulate comparisons within a block by truthful zero and others by signed comparisons of its bits. Earlier internal answers were truthful zero. Logical rereads are permitted in the relaxation, regardless of physical history.

As in [Euler's eight-shore reduction](https://github.com/eliottcassidy2000/math/blob/7d0a2585abe3fe68b4270c31fa0bce18716be67b/research/euler-gilbreath-one-lie-eight-shores-exact.md), both final bridges must be read before the penultimate closure: contracting everything else leaves the two-bit game, with 4-k2 reads after this closure if k2 of the two bridges have already been queried. The two-bit game cannot finish in four from scratch or three after its first zero; this holds with repeats. Thus all eight tree queries precede both final closures. The first repair path is centered at the anchor (otherwise a nonzero challenge has more than four nested candidates with only two reads), and both remaining bridges directly attach a leaf to the path (the final two-edge path after contraction must have anchor at its midpoint). There are precisely 28 attachment pairs.

[Euclid independently allows all logical rereads in the off-zero replay](https://github.com/eliottcassidy2000/math/blob/df3c19da5d57bcce042dbd6a6d51ee68310aa4ec/research/euclid-gilbreath-eight-shores-unlimited-copies-maximal-cycle-obstruction.md), excluding maximal clean-cycle recursion at higher r. Our new test supplies every subset of zero tree queries as a pre-read prefix, and asks if the fixed zero-branch tree and closures can be completed, allowing any logical comparison on all altered transcripts. The (C,D,t) recursion is unchanged: C clean; D one lie spent; t future queries. For k=0,...,8, surviving (shape,subset) counts are

    0,0,0,0,0,2,22,18,28.

The two size-five witnesses are (a,b,mask)=(0,3,158),(3,6,94), reflected versions of one another. Here the path has positions 0,...,6, anchor 3, leaf attachments a,b, bits 0,...,5 mark path edges and bits 6,7 the two leaf edges. The replay visits 236567 nonterminal off-zero states. This proves the stated necessary chronology even allowing unlimited logical copies. The higher boundary itself remains open.

Replay adapted from Euler, including arbitrary logical rereads (same memo key as Euclid) and new subset-state census:

```js
function survey(){
const n=8,K=256,U=(1n<<256n)-1n,e=[],idx={};const single=x=>!(x&(x-1n));
for(let i=0;i<=n;i++)for(let j=i+1;j<=n;j++){let a=[0n,0n,0n];for(let x=0;x<K;x++)a[1+(i?((x>>(i-1))&1):0)-((x>>(j-1))&1)]|=1n<<BigInt(x);idx[i+','+j]=e.length;e.push(a);}
const E=(a,b)=>idx[[a,b].sort((a,b)=>a-b).join(',')],bit=e.map((_,i)=>1n<<BigInt(i));let calls=0;const cache=new Map();
function ok(C,D,used,t){
if(single(C|D))return true;if(!t||t===1&&C||t===2&&!single(C))return false;
const key=(C<<260n)|(D<<4n)|BigInt(t);if(cache.has(key))return cache.get(key);calls++;
for(let i=0;i<e.length;i++){
const a=e[i];let g=true;for(const z of [1,0,2]){const A=a[z],c=C&A,d=(D&A)|(C&(U^A));if((c|d)&&!ok(c,d,used|bit[i],t-1)){g=false;break;}}
if(g&&(!C||ok(0n,C,used|bit[i],t-1))){cache.set(key,true);return true;}
}cache.set(key,false);return false;}
const path=[1,2,3,0,4,5,6],pe=path.slice(1).map((v,i)=>E(path[i],v)),ce=E(1,6),de=E(7,8);
let rows=[],sizes=Array(9).fill(0),examples={};
for(let a=0;a<7;a++)for(let b=a;b<7;b++){
const es=[...pe,E(path[a],7),E(path[b],8)];
const prefix=mask=>{let C=U,D=0n,used=0n;for(let i=0;i<8;i++)if(mask>>i&1){let j=es[i],A=e[j][1];D=(D&A)|(C&(U^A));C&=A;used|=bit[j];}return [C,D,used];};
function pass(C,D,used,i,t){return [0,2,3].every(z=>{const A=e[i][z]??0n,c=C&A,d=(D&A)|(C&(U^A));return !(c|d)||ok(c,d,used|bit[i],t);});}
const [C,D,used]=prefix(255),A=e[ce][1],c=C&A,d=(D&A)|(C&(U^A));
if(!pass(C,D,used,ce,2)||!pass(c,d,used|bit[ce],de,1)){rows.push([a,b,"closing fail"]);continue;}
let survivors=[];for(let j=0;j<8;j++){const [x,y,u]=prefix(255^(1<<j));if(pass(x,y,u,es[j],3))survivors.push(j);}
let memo=new Map([[255,true]]);function Z(mask){if(memo.has(mask))return memo.get(mask);const [x,y,u]=prefix(mask),t=10-mask.toString(2).replaceAll('0','').length;for(let j=0;j<8;j++)if(!(mask>>j&1)&&Z(mask|1<<j)&&pass(x,y,u,es[j],t)){memo.set(mask,true);return true;}memo.set(mask,false);return false;}for(let mask=0;mask<256;mask++){if(Z(mask)){let k=mask.toString(2).replaceAll('0','').length;sizes[k]++;(examples[k]??=[]).push([a,b,mask]);}}
}
return {rows,calls,sizes,examples};}
console.log(survey());
```

## Archive transfers

- [THM-2230, July planar Jacobian response fiber](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/01-canon/theorems/THM-2230-planar-jacobian-response-fiber-and-exact-target-shear-quotient.md): retain exact response kernel; here restrict tapes to block constants so internal queries vanish literally.
- [October Singer57 exceptional quartic boundary](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/session35_dimensions_dualities_20261023/FOURTH_ORDER_E7_BOUNDARY.md): lower-order compatibility can fail to lift; here equality in repair capacity does not give an adaptive policy.
- [October golden five-cycle marked poset seam](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/golden_order_bridge_20261014j.md): retain a closing-edge label when cutting an odd cycle. Here the two closing chords and their signed fault alternatives are retained, not merely the zero tree.

These are proof-method transfers, not equivalences to those source problems. Formal binary tapes, not actual-prime adjacency.
