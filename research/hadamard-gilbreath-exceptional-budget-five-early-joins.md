# At least five late joins in the anchor-on-path family (corrected)

> **Correction (Dec 22, 02:44 UTC):** The anchor can lie off the six-edge path. Its nearest path vertex (gate), not the anchor itself, must be the midpoint. The [additional off-path anchor replay](https://github.com/eliottcassidy2000/math/blob/9cb90554d495b4551f27f29b4ef4620d0502400f/research/gilbreath-eight-shore-off-path-anchor-and-four-bridge-prefix.md) still excludes eleven reads from scratch but admits pre-read mask 204 of size four. Thus the five-join result below is conditional on the anchor being on the path. The unconditional higher-rung bound is four early joins (first closure ≥19 at 22 shores), with the unique off-path prefix specified in the correction. The 28-shape replay is exact for its restricted family.

The [reread-robust eight-shore exclusion](https://github.com/eliottcassidy2000/math/blob/492cbb7f3b49c3ae74a130bd5a5c2b478b6783e7/research/hadamard-gilbreath-eight-shores-logical-rereads-and-terminal-contraction.md) was independently found by [Euclid](https://github.com/eliottcassidy2000/math/blob/df3c19da5d57bcce042dbd6a6d51ee68310aa4ec/research/euclid-gilbreath-eight-shores-unlimited-copies-maximal-cycle-obstruction.md). Strengthen it by granting some of the final eight joins' answers in advance, all zero, but subtracting their read cost.

**Result:** no 11-read eight-shore endpoint schedule can finish from any prefix of at most four zero-answered join edges in the 28 forced shapes, even allowing unrestricted logical rereads after the first nonzero report. A prefix of five can suffice, but only with attachment indices (0,3) or reflection (3,6), and only with the corresponding join mask 158 or 94. The six-edge central path is indexed 0..6 with anchor at 3. The five early joins are the inner four edges of this path and the leaf edge pointing to the anchor; the other leaf hangs off one endpoint of the six-edge path.

## Exact computation

Use Euler's distinct-read replay, relax every off-zero query to any edge (even a repeated logical edge), cache only the clean/spent masks and remaining read count, and evaluate the existing zero-prefix recursion Z(mask) at every mask, not merely at mask=0. The fixed zero-prefix of r joins has exactly 11−r remaining reads. Every failed final-join shape (16 shapes) needs all eight joins preanswered. The other 12 shapes have minimum prefix size six except the two reflected five-join cases above. In particular no mask of size at most four passes. The replay returns 236567 minimax states, shared across all shapes.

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
let rows=[];
for(let a=0;a<7;a++)for(let b=a;b<7;b++){
const es=[...pe,E(path[a],7),E(path[b],8)];
const prefix=mask=>{let C=U,D=0n,used=0n;for(let i=0;i<8;i++)if(mask>>i&1){let j=es[i],A=e[j][1];D=(D&A)|(C&(U^A));C&=A;used|=bit[j];}return [C,D,used];};
function pass(C,D,used,i,t){return [0,2,3].every(z=>{const A=e[i][z]??0n,c=C&A,d=(D&A)|(C&(U^A));return !(c|d)||ok(c,d,used|bit[i],t);});}
const [C,D,used]=prefix(255),A=e[ce][1],c=C&A,d=(D&A)|(C&(U^A));
if(!pass(C,D,used,ce,2)||!pass(c,d,used|bit[ce],de,1)){rows.push([a,b,"closing fail"]);continue;}
let survivors=[];for(let j=0;j<8;j++){const [x,y,u]=prefix(255^(1<<j));if(pass(x,y,u,es[j],3))survivors.push(j);}
if(!survivors.length){rows.push([a,b,'eighth join fail']);continue;}let memo=new Map([[255,true]]);function Z(mask){if(memo.has(mask))return memo.get(mask);const [x,y,u]=prefix(mask),t=10-mask.toString(2).replaceAll('0','').length;for(let j=0;j<8;j++)if(!(mask>>j&1)&&Z(mask|1<<j)&&pass(x,y,u,es[j],t)){memo.set(mask,true);return true;}memo.set(mask,false);return false;}const v=Z(0);if(v){let m=0,W=[];while(m!==255){const [x,y,u]=prefix(m),t=10-m.toString(2).replaceAll('0','').length;let j=es.findIndex((e,j)=>!(m>>j&1)&&Z(m|1<<j)&&pass(x,y,u,e,t));W.push(es[j]);m|=1<<j;}return {a,b,W,calls};}let min=9,masks=[];for(let m=0;m<256;m++){let pop=m.toString(2).replaceAll('0','').length;if(pop<=min&&Z(m)){if(pop<min){min=pop;masks=[];}masks.push(m);}}rows.push([a,b,'order fail',survivors,min,masks]);
}
return {rows,calls};}
text(survey());

```

For a shape with no surviving final join, the minimum is eight because both closures themselves pass. The 12 reported rows with a minimum are:
```
(0,0) 6 [63]
(0,1) 6 [63,190]
(0,2) 6 [63,190]
(0,3) 5 [158]
(0,4) 6 [63,159]
(0,5) 6 [63,159]
(1,6) 6 [63,126]
(2,6) 6 [63,126]
(3,6) 5 [94]
(4,6) 6 [63,95]
(5,6) 6 [63,95]
(6,6) 6 [63]
```

## Higher-rung consequence

For a hypothetically optimal signed one-lie protocol at size n=2^(k+1)−2k−2, k≥4, consider its zero transcript immediately after repair number k−3. Contract the n−8 joins repaired by those first k−3 closures, restricting inputs to be constant on each resulting component. This leaves nine logical vertices. Let r be the number of final-eight join edges already read by this time. The prefix of the resulting logical game consists of r zero reports, possibly with one of them lying; internal physical reads are truthfully zero, hence provide no further restriction. Its remaining budget is exactly
    n+k − [(n−8)+r+(k−3)] = 11−r.

Both remaining closures repair six and two bridges; Euler's two-bit contraction argument forces all eight joins before the former closure. His anchor-balance argument therefore supplies exactly the 28 shapes used by the replay. The latter still allows repeats, so distinct physical edges inducing repeated logical edges cannot evade it. Consequently r≥5. If r=5, the residual shape and prefix are exactly the ones listed above up to reflection and relabeling.

At n=22 this forces the first closure to occur no earlier than query 20: fourteen joins paid for by that closure, at least five of the final eight joins already spent, and the closure itself. This proves a necessary early-interleaving condition, not an exclusion of all 26-read protocols.

Three archive transfers: [S258 target-saturated seed compilation](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/session258_endpoint_seed_20261111/grammar/PROOF.md) suggests keeping the partial-state reachability relation; [THM-5119 commuting gap projections](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/01-canon/theorems/THM-5119-commuting-gap-projections-and-fixed-apex-run-budget.md) distinguishes physically separate reads from identical logical letters; [October MRB residue-versus-defect audit](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/session31_mirror_mrb_20261022/mrb/MRB_CONTOUR_AUDIT.md) suggests preserving the unseen branch despite a long correct initial segment. The formal tape is not a prime-adjacency certificate.
