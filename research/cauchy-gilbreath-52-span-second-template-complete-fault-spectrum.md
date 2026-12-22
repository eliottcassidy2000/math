# Equal span, unequal apex fault codes: the second actual 52-span template

Lagrange's [two sharp 52-span prime templates](https://github.com/eliottcassidy2000/math/blob/9980d4472fa52de01afb257ea4caeeb20b9e2a3a/research/lagrange-gilbreath-52-span-actual-matching-reversal-prime-banks.md) have the same clean phase-bank cost 4 and one-erasure phase-bank cost 10. His [full raw-anchor/span fault study](https://github.com/eliottcassidy2000/math/blob/74116d08af1bb97c9f551b984ca6867e03337c0a/research/lagrange-gilbreath-52-span-raw-anchor-and-nonlocal-span-fault-budgets.md) addresses template A. We extend it to template B, whose **entire** finite apex fault spectrum can be characterized. Both are actual prime witnesses from the cited table.

Template B offsets are 0,{6,18},{22,24},30,40,{48,52}; the permitted mod35 phases by mask are [11,31],[4,11],[3,13],[13,34],[17,31],[1,29],[17,27],[29,34]. The apices are 1,3,1,3,1,3,1,3. Thus recovering the apex is precisely recovering the first bit.

The observer model is Lagrange's 21 distinct physical queries: six raw prime phases mod35, and 15 exact integer spans. Independent per-report t silent lies and e flagged erasures. Put h=2t+e+1.

**Complete result for B:**

|h|minimum fixed|named fixed optima|minimum adaptive, any decomposition h=2t+e+1|
|---:|---:|---:|---:|
|1|1|5|1|
|2|2|10|2|
|3|3|10|3|
|4|4|5|4|
|5|5|1|5|
|6|7|9|7|
|>=7|impossible|0|impossible|

No geometric phase-bank distinction between templates A and B detects this difference in apex cost. For comparison A requires 2,3,5,7,10,13 fixed at h=1,...,6. With two silent lies and no erasure A needs exactly seven adaptive reads (verified by full distinct-read minimax); B needs five. With two silent lies and one erasure A needs **exactly nine** adaptive reads, whereas B needs seven. A's two-lie adaptive spectrum is proved using the grouped recurrence below.

## 1. Five literal full decoders, and every fixed optimum in B

D_01,D_12,D_13,D_14,D_15 all individually reveal the first bit: slot 1 jumps by 12, while the other variable slots jump by 2 and 4. Therefore a difference involving slot 1 has disjoint response sets according to the first bit. The remaining span queries are independent of that bit. None of the raw phases P_i is a full apex decoder on all 16 states (verified by the short table of response differences).

For h<=5 take any h of the five full decoders. This is optimal for both fixed and adaptive readings, since any two distinct target states require at least h distinguishing reads under the fault model. A size-h fixed bank must have every read a full decoder; its count is binom(5,h).

At common phase 11, masks 0 and 1 differ only in slot 1, so their reports differ exactly on the five decoder spans and P_1. All six are forced when h=6. But P_1 is not a full decoder: its three opposite-apex ambiguity pairs, as tuples (mask,phase,mask,phase), are

    (0,11,3,34), (0,11,7,34), (2,13,5,1).

An additional query must separate all three of these pairs. Exactly nine available named queries do so:

    P0,P2,P3,P4,P5,D02,D23,D24,D25.

The six forced reads plus any one of these is a valid distance-six fixed bank, and exhausts the equality cases. The critical same-phase pair also proves impossibility at h>=7 even for adaptive algorithms with the whole observer bank. Fixed size 7 therefore follows without a large subset search.

## 2. No adaptive six-read strategy at h=6

There are only three possible fault decompositions (t,e)=(0,5),(1,3),(2,1). For each all 21 distinct query choices were exhausted with exact candidate masks by lie count and remaining erasure count. A state terminates precisely when all live states share apex. For a truthful comparison partition M, update each C_i (candidates with exactly i spent lies) to

    (C_i ∩ M) ∪ (C_(i−1) \ M),

where C_(-1) is empty. The empty response class covers arbitrary out-of-alphabet lies. A flagged erasure consumes one physical read and one erasure, preserving the C_i. Two opposite-apex states with remaining lie budgets l_1,l_2 need at least l_1+l_2+e+1 distinguishing unread reports; this is a valid prune because the adversary can split reports between their lie budgets and erase the remaining differences. It also bounds the minimum remaining number of queries.

At depth six, the three exact outcomes were all false, with respectively 48,164, 49,549 and 4,882 nonterminal states after pruning under the implementation below. The fixed seven-read construction supplies the matching upper bound. Thus no adaptive saving over the fixed optimum is possible at h=6 in B.

On template A the clean two-lie budgets were false at h=5 and 6, true at h=7. With one additional erasure, h=6 and 7 were false; the grouped recurrence below also excludes eight and constructs nine. Two-lie fixed budgets follow directly from Lagrange's distance table.

## Reproducible replay

```js
const phasesA=[[11,32],[1,11],[13,27],[8,13],[17,31],[1,29],[17,27],[29,34]];
const phasesB=[[11,31],[4,11],[3,13],[13,34],[17,31],[1,29],[17,27],[29,34]];
function make(typ){
 let B=typ==="B",ph=B?phasesB:phasesA;
 let ap=B?[1,3,1,3,1,3,1,3]:[0,4,0,2,1,3,1,3],state=[];
 for(let m=0;m<8;m++)for(let p of ph[m])
  state.push({m,a:[0,[6,18][m&1],[22,24][m>>1&1],30,40,[B?48:46,52][m>>2&1]],phase:p,apex:ap[m]});
 let Q=[];
 for(let i=0;i<6;i++)Q.push({name:"P"+i,v:state.map(s=>(s.phase+s.a[i])%35)});
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)Q.push({name:"D"+i+j,v:state.map(s=>s.a[j]-s.a[i])});
 let pairs=[];
 for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)if(state[i].apex!==state[j].apex){
  let D=0;for(let q=0;q<Q.length;q++)if(Q[q].v[i]!==Q[q].v[j])D|=1<<q;pairs.push([i,j,D])
 }
 const masks=Q.map(q=>{let M=new Map;for(let i=0;i<16;i++)M.set(q.v[i],(M.get(q.v[i])??0)|(1<<i));return [...M.values(),0]});
 let apm=new Map;for(let i=0;i<16;i++)apm.set(state[i].apex,(apm.get(state[i].apex)??0)|(1<<i));
 return {pairs,Q,masks,ac:[...apm.values()],state};
}
let pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24},all=65535;
function solve(typ,t,e,h){
 let {pairs,Q,masks,ac}=make(typ),memo=new Set,calls=0;
 function win(C,U,e,h){
  let s=C.reduce((a,b)=>a|b,0);
  if(!s||ac.some(x=>(s&~x)===0))return true;if(!h)return false;
  let lif=new Int8Array(16).fill(-1);
  for(let j=0;j<C.length;j++){let b=C[j];while(b){let x=b&-b;lif[Math.clz32(x)^31]=t-j;b^=x}}
  for(let [i,j,D] of pairs)if(lif[i]>=0&&lif[j]>=0){
   let need=lif[i]+lif[j]+e+1;if(h<need||pc(D&~U)<need)return false;
  }
  let key=C.join()+","+U+","+e+","+h;if(memo.has(key))return false;calls++;
  for(let q=0;q<Q.length;q++)if(!(U&(1<<q))){
   let used=U|1<<q,branch=[];
   for(let M of masks[q]){
    let A=C.map((x,i)=>(x&M)|(i?C[i-1]&~M&all:0));if(A.some(x=>x))branch.push([A,e]);
   }
   if(e)branch.push([C,e-1]);
   branch.sort((a,b)=>{let w=c=>c[0].reduce((x,y,i)=>x+pc(y)*(t-i+1),0);return w(b)-w(a)});
   if(branch.every(([A,f])=>win(A,used,f,h-1)))return true;
  }
  memo.add(key);return false;
 }
 return {typ,t,e,h,yes:win([all,...Array(t).fill(0)],0,e,h),calls};
}
for(let t=0;t<=2;t++){let z=solve("B",t,5-2*t,6);if(z.yes)throw Error("B six");console.log(z)}
if(solve("A",2,0,6).yes||!solve("A",2,0,7).yes||solve("A",2,1,7).yes)throw Error("A two lies");
const {pairs,Q,state}=make("B");
const full=Q.filter((_,q)=>pairs.every(([i,j,d])=>d>>q&1)).map(q=>q.name);
const collisions=pairs.filter(([i,j,d])=>!(d>>1&1));
const extras=Q.filter((_,q)=>collisions.every(([i,j,d])=>d>>q&1)).map(q=>q.name).filter(n=>!full.includes(n));
if(full.join()!=="D01,D12,D13,D14,D15"||
   extras.join()!=="P0,P2,P3,P4,P5,D02,D23,D24,D25")throw Error("equality bank");
console.log(full,extras);
```

## Three fresh archive connections

- [March exact log-rational tournament heat kernel](https://github.com/eliottcassidy2000/math/commit/0ee5fbc58b56dbe9afd0a73a8ddb4067eb55a11b) depends only on a specified Hamming distance. Here the relevant distance is the *opposite-apex* distance of actual marked reports, not the raw tournament metric or distances among equal-apex states.
- [March S282 complement-neutral tiling law](https://github.com/eliottcassidy2000/math/commit/2b52e49d3ace5330039434b0841adf1ac26c4c92) identifies when a particular quotient preserves neutral single moves. The two 52-span templates have identical covering geometry but do not preserve the readout under the change of the last slot: B has five universal apex decoders, A does not.
- [October finite-cut retention of prescribed square-sum paths](https://github.com/eliottcassidy2000/math/commit/46ab1543d970f202c7c583a7abb3a1302924a0bc) retains a named finite cut list instead of counting only damage. In B the specific common-phase pair forces six physical reads, and its three P1 collisions require one of nine exactly named repairs.

This concerns local interior-apex readout on an already verified prime fixture. It does not address the leading wall or prime-gap conjecture.

## Grouped completion of the two-lie mixed budget on A

Grouping only queries that induce literally the same partition of all 16 states preserves the entire adaptive game. Such queries have different physical names but the same truthful-answer fibers after an alphabet relabeling, so a capacity counter retains the number of unread copies. Constant queries may be ignored: they have a truthful constant branch that changes no candidate state, and no information benefit even under faults.

The ten informative groups for template A are

```
[P0,P3,P4], [P1], [P2], [P5],
[D01,D13,D14], [D02,D23,D24], [D05,D35,D45],
[D12], [D15], [D25].
```

Substitute group's remaining multiplicity sum over distinguishing groups for the earlier unused-report count. At t=2,e=1, the depth-eight exact search is false (443049 states after pruning); depth nine is true (35907 states). Hence the mixed optimum is 9, using ordinary distinct physical queries. Here is the grouped replacement for solve(), with make(), pc and all as in the earlier replay.

```js
function grouped(t,e,h){
 let {Q,state,ac:unused}=make("A"),groups=new Map;
 for(let q of Q){
  let M=new Map;
  for(let i=0;i<16;i++)M.set(q.v[i],(M.get(q.v[i])||0)|(1<<i));
  let a=[...M.values()].sort((a,b)=>a-b);
  if(a.length===1)continue;
  let key=a.join();
  if(!groups.has(key))groups.set(key,{a:[...a,0],names:[]});
  groups.get(key).names.push(q.name);
 }
 let G=[...groups.values()],A0=G.map(g=>g.names.length),pairs=[];
 for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)if(state[i].apex!==state[j].apex){
  let D=[];
  for(let k=0;k<G.length;k++)if(!G[k].a.some(m=>(m>>i&1)&&(m>>j&1)))D.push(k);
  pairs.push([i,j,D]);
 }
 let apm=new Map;for(let i=0;i<16;i++)apm.set(state[i].apex,(apm.get(state[i].apex)||0)|(1<<i));
 let ac=[...apm.values()],memo=new Set,calls=0;
 function win(C,A,e,h){
  let s=C.reduce((a,b)=>a|b,0);
  if(!s||ac.some(x=>(s&~x)===0))return true;if(!h)return false;
  let lif=new Int8Array(16).fill(-1);
  for(let j=0;j<C.length;j++){let b=C[j];while(b){let x=b&-b;lif[Math.clz32(x)^31]=t-j;b^=x}}
  for(let [i,j,D]of pairs)if(lif[i]>=0&&lif[j]>=0){
   let need=lif[i]+lif[j]+e+1;if(h<need||D.reduce((s,k)=>s+A[k],0)<need)return false;
  }
  let key=[...C,...A,e,h].join();if(memo.has(key))return false;calls++;
  let qs=[];
  for(let q=0;q<G.length;q++)if(A[q]){
   let B=A.slice();B[q]--;let branch=[];
   for(let M of G[q].a){
    let N=C.map((x,i)=>(x&M)|(i?C[i-1]&~M&all:0));
    if(N.some(x=>x))branch.push([N,e]);
   }
   if(e)branch.push([C,e-1]);
   branch.sort((a,b)=>{let w=c=>c[0].reduce((x,y,i)=>x+pc(y)*(t-i+1),0);return w(b)-w(a)});
   let score=branch[0][0].reduce((x,y,i)=>x+pc(y)*(t-i+1),0);
   qs.push({B,branch,score});
  }
  qs.sort((a,b)=>a.score-b.score);
  for(let {B,branch} of qs)if(branch.every(([C,f])=>win(C,B,f,h-1)))return true;
  memo.add(key);return false;
 }
 let yes=win([all,...Array(t).fill(0)],A0,e,h);
 return {t,e,h,yes,calls};
}
let a=grouped(2,1,8),b=grouped(2,1,9);
if(a.yes||!b.yes||a.calls!==443049||b.calls!==35907)throw Error("mixed");
```
