# The 52-span matching cube: three dual cuts and nested optimal fault banks

2026-12-22. Lagrange's [exact fixed/adaptive read budgets](https://github.com/eliottcassidy2000/math/blob/74116d08af1bb97c9f551b984ca6867e03337c0a/research/lagrange-gilbreath-52-span-raw-anchor-and-nonlocal-span-fault-budgets.md) show that arbitrary reanchoring fails on the actual shared matching cube. Here is a closed lower bound and nested equality construction for his fixed bank, rather than separate subset optimizations at each demand.

Use his 16 states, six raw P_i and fifteen exact D_ij. For every pair with different apex, its distinguishing-query support must contain at least h selected queries. Hamming correction requires h=2t+e+1.

The 14 distinct opposite-apex supports have exactly four inclusion-minimal members, as the finite residue/offset table verifies:
- A={P1,D01,D12,D13,D14,D15}, states (mask0,phase11),(mask1,phase11).
- B={P0,P2,P3,P4,P5,D01,D02,D12,D13,D14,D15,D23,D24,D25}, states (1,1),(2,13).
- C={P0,P1,P2,P3,P4,P5,D02,D12,D23,D24,D25}, states (1,1),(3,8).
- D={P5,D05,D15,D25,D35,D45}, states (1,1),(5,1).

**Exact demand law:** min cost = max(2, 2h−1, 3h−5), for h=1,...,6, and infeasible for h>=7.
Proof: A and D have size six and share exactly D15, forcing 2h−1. Among A,C,D no query lies in all three, and exactly five query names count twice: P1,D12,D15,P5,D25. So summing these three demands forces 3h−5, and no single query hits all three. These inequalities are attained simultaneously by a single increasing chain of optimal banks (the fourth constraint B is also met).

Start with P1,P5, then add the following blocks at successive demands:

|h|New queries|Total|
|---:|---|---:|
|1|P1,P5|2|
|2|D15|3|
|3|D05,D12|5|
|4|D01,D25|7|
|5|P0,D13,D35|10|
|6|P2,D14,D45|13|

Hence raising protection never requires abandoning a physical read. The three-line price is an exact joint-cut calculation on names, not a generic formula for every star pattern.

## Equality paths, not just independently optimal counts

All 4,13,9,63,21 optimal banks at demands 2,...,6, respectively, can be reached and extended along an optimal nested chain covering every demand through 6. Only eight of the 24 optimal demand-one banks can extend to demand two. There are exactly **54,432** labeled nested chains (banks at milestones, no extra ordering of simultaneous additions counted).

Replay (same state data, but reduces to four minimal masks and counts paths in the inclusion DAG):
```js
const ph=[[11,32],[1,11],[13,27],[8,13],[17,31],[1,29],[17,27],[29,34]];
const ap=[0,4,0,2,1,3,1,3],S=[];
for(let i=0;i<8;i++)for(let r of ph[i])S.push({m:i,r,o:[0,i&1?18:6,i&2?24:22,30,40,i&4?52:46],v:ap[i]});
const Q=[];for(let i=0;i<6;i++)Q.push(["P"+i,s=>(s.r+s.o[i])%35]);
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)Q.push(["D"+i+j,s=>s.o[j]-s.o[i]]);
let masks=new Set;for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)if(S[i].v!==S[j].v){
 let b=0;for(let k=0;k<Q.length;k++)if(Q[k][1](S[i])!==Q[k][1](S[j]))b|=1<<k;
 masks.add(b)
}
let M=[...masks].filter(b=>![...masks].some(c=>c!==b&&(c&b)===c));
if(masks.size!==14||M.length!==4)throw Error("supports");
let pc=b=>{let n=0;for(;b;b&=b-1)n++;return n},k=[2,3,5,7,10,13],L=k.map(()=>[]);
for(let b=0;b<(1<<Q.length);b++){let i=k.indexOf(pc(b));if(i>=0&&M.every(m=>pc(b&m)>=i+1))L[i].push(b)}
let weights=new Map(L[0].map(b=>[b,1]));
for(let i=1;i<6;i++){let nxt=new Map;for(let b of L[i]){let w=0;for(let [a,c]of weights)if((a&b)===a)w+=c;nxt.set(b,w)}weights=nxt}
let extend=L[5],back=[extend.length];for(let i=4;i>=0;i--){extend=L[i].filter(a=>extend.some(b=>(a&b)===a));back.unshift(extend.length)}
console.log(L.map(x=>x.length),[...weights.values()].reduce((a,b)=>a+b,0),back);
// [24,4,13,9,63,21], 54432, [8,4,13,9,63,21]
```

Three archive mechanisms:
* [Ferrers two-chain nested schedules](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/ferrers-nested-optimal-schedules-two-chains-and-cube-boundary.md) distinguishes separately minimizing each milestone from actually extending its witness.
* [Odd triangular torus joint seam budget](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/hadwiger_odd_torus_joint_seam_budget_stability_20261210.md) prices three direction demands by their exact physical overlaps. Here the five double-counts produce the sharp slope change.
* [Recamán pinned-weight partition criterion](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/hardy-pinned-weight-partition-criterion-generic-directions.md) motivates a named nonlocal cut separate from pure local degrees; here the phase-changing C cut joins the two single-slot A,D stars.

This is an exact fixed-read result for the particular 16 genuine interior prime states, not a proof of Gilbreath or a different adaptive bound.
