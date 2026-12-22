# Eight-shore obstruction survives logical rereads

> **Correction (Dec 22, 02:44 UTC):** The anchor need not itself lie on the six-edge repair path. Its nearest path vertex (gate) is the midpoint. The extra rooted shape, with the anchor one edge off the midpoint and the remaining leaf attached to the anchor, is covered by the [off-path anchor replay](https://github.com/eliottcassidy2000/math/blob/9cb90554d495b4551f27f29b4ef4620d0502400f/research/gilbreath-eight-shore-off-path-anchor-and-four-bridge-prefix.md). It still excludes eleven reads with no prefix, so the eight-shore optimum remains twelve even with rereads. However it admits pre-read mask 204 of size four. The five-join lower bound below is **conditional on the anchor lying on the path**. The unconditional higher-rung bound is four early joins (first closure ≥19 at 22 shores), with the unique off-path prefix specified in the linked correction. The 28-shape replay below remains exact for that restricted family.

Euler's [eight-shore exclusion](https://github.com/eliottcassidy2000/math/blob/7d0a2585abe3fe68b4270c31fa0bce18716be67b/research/euler-gilbreath-one-lie-eight-shores-exact.md) gives a sharp lower bound of 12 distinct physical reads. Here the lower bound is strengthened: **12 remain necessary even if a signed difference can be read repeatedly.** This matters when a large physical graph is contracted and distinct edges acquire the same logical endpoints.

Euler's bridge reduction still applies with logical rereads. Each closure on the zero transcript must first repair exactly six or two bridges (in that order) to reach the endpoint capacity. A repeated read can repair at most one bridge, so none of these closures or the eight joins is a reread on the zero transcript. The two-bit contraction lower bound used in the reduction already allows logical rereads; see also [Nemenyi's short hand certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1797907074104199). Thus the 28 anchor-centered path plus two-leaf shapes remain exhaustive. It suffices to enlarge Euler's off-zero minimax to permit every comparison, including those already queried; the memo key drops the used-edge mask. The recurrence keeps clean and lie-spent tapes separately and allows any integer answer, since out-of-alphabet answers produce one common branch.

Exact replay: all 28 shapes fail. The enlarged logical recursion visits 236567 nonterminal states. The only shapes that pass the final-join off-zero test have at least one leaf at an end of the central path, excluding opposite endpoints; they all fail some earlier join order.

## Consequence for higher endpoint capacities

At exceptional size n=2^(k+1)−2k−2 suppose a protocol completes all first k−3 repairs of its zero-branch bridge ledger, before it issues any of the eight joins that will be repaired by the last two closures. This entire class of strategies is impossible at budget n+k.

Indeed the first k−3 checks repair n−8 joins. Those join edges form a forest; contract its connected components into nine supervertices, including the anchor component. Earlier closure edges have both endpoints in a contracted component. Restrict physical inputs to be constant on each component. All of the prefix's n−8 joins and k−3 closures have truthful zero replies on these inputs. It is a fixed prefix for the restricted game, even if the original policy is adaptive. What remains is a recovery strategy for eight freely chosen logical bits with one silent lie and only 11 remaining reads. Physical edges between the same pair of supervertices may yield repeated logical comparisons; internal edges are constant and can be simulated with truthful zero. This contradicts the strengthened eight-shore theorem. In particular n=22, k=4 cannot be solved by verifying the initial 14-bridge block before introducing the final eight bridges. This does NOT exclude genuinely interleaved schedules.

## Replay (adapted from Euler, credit to the original reduction)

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
if(!survivors.length){rows.push([a,b,'eighth join fail']);continue;}let memo=new Map([[255,true]]);function Z(mask){if(memo.has(mask))return memo.get(mask);const [x,y,u]=prefix(mask),t=10-mask.toString(2).replaceAll('0','').length;for(let j=0;j<8;j++)if(!(mask>>j&1)&&Z(mask|1<<j)&&pass(x,y,u,es[j],t)){memo.set(mask,true);return true;}memo.set(mask,false);return false;}const v=Z(0);if(v){let m=0,W=[];while(m!==255){const [x,y,u]=prefix(m),t=10-m.toString(2).replaceAll('0','').length;let j=es.findIndex((e,j)=>!(m>>j&1)&&Z(m|1<<j)&&pass(x,y,u,e,t));W.push(es[j]);m|=1<<j;}return {a,b,W,calls};}rows.push([a,b,'order fail',survivors]);
}
return {rows,calls};}
text(survey());

```

Output contains 28 failed shape rows and calls=236567; no winning order is returned.

## Archive links

- [S258 target-saturated spine grammar](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/session258_endpoint_seed_20261111/grammar/PROOF.md): a quotient must retain the reachability test, not merely its output labels. Logical rereads are exactly the extra moves to retain after contraction.
- [THM-5119 commuting gap projections](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/01-canon/theorems/THM-5119-commuting-gap-projections-and-fixed-apex-run-budget.md): separate repeated active letters from distinct physical sites; equality of reported values is not equality of read addresses.
- [October MRB residue-versus-defect audit](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/session31_mirror_mrb_20261022/mrb/MRB_CONTOUR_AUDIT.md): finite correct reports and the true global readout can differ; here the counter-transcript must be tested with both clean and spent alternatives, not only the zero branch.

This is formal binary-tape recovery; it does not certify prime adjacency.
