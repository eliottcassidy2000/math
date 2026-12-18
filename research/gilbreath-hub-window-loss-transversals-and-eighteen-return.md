# Forced prime losses on shorter windows of the cap-291 hub

Use the [five-block indexed return alphabet](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). Each of the 108 returns has 180 half-gaps and advances the origin by 60,060. For a prime outside the base wheel, let (c(p)) be the greatest number of successive returns it can individually allow. At depth (m) the bank contains exactly the primes with (c(p)\ge m), counting larger automatic primes as usual. Different primes may choose different phases, but each prime transports its phase along the entire word.

## Window-loss principle

Let (W) be any (n)-return word passing every individually (n)-permissive prime. In any contiguous (m)-return window of (W), (m<n), take the set (F) of individually (m)-permissive primes that reject the window (there is no starting phase for that prime). For every inconsistent depth-(m) bank (E), (F\cap E\ne\varnothing); in fact (F\cap E\subseteq\{p\in E:m\le c(p)<n\}). A good starting phase for (W), shifted by the start of the window, remains good for the window, so no prime with (c(p)\ge n) can occur in (F). If (F) missed (E), the window would give one common word and compatible local phases for the entire inconsistent bank, a contradiction. This concerns each window separately and does not equate phases selected independently on different windows.

## Exactly which capacities expire

The following are certified inconsistent test sets, with individual capacities in the same order. No exhaustive classification of inconsistent sets is needed for this argument.

| Short depth | Inconsistent test set | Individual capacities |
|---:|:---|:---|
| 6 | 199, 223 | 7, 6 |
| 7 | 199, 241, 263 | 7, 7, 7 |
| 11 | 331, 353 | 11, 11 |
| 12 | 283, 359 | 12, 12 |
| 14 | 397, 587 | 14, 14 |
| 17 | 467, 541, 677 | 18, 17, 17 |
| 17 | 463, 593, 677 | 18, 17, 17 |
| 26 | 709, 757 | 26, 26 |

In particular **each of the two 17-return windows of any full-bank 18-return survivor either hits all residue classes at 677, or hits all residue classes at both 541 and 593**. Here “hits all residue classes” means that the endpoint offsets, before any starting value is added, cover the full prime field. The argument excludes losing just 541 or just 593 while preserving 677; it is stronger than saying only that the short window is not a survivor. The two depth-17 obstructions both survive on paper, but their respective 467 and 463 arms remain mandatory at depth 18 and so cannot be the lost arms. At depth 19 those two arms also expire, and the same calculation only forces 677 or a pair from {467,541} times {463,593}. No actual prime run is a consequence.

The [through-30 horizon census](https://github.com/eliottcassidy2000/math/blob/df079f5700c78c530b6bdc8b402ffe43062f8965/research/weil-gilbreath-hub-depth-reentry-through-thirty.md) gives nonvacuity of 18. The [four/five-window calculation](https://github.com/eliottcassidy2000/math/blob/37267a30c90a6b304627172dd178706790b87877/research/gilbreath-hub-depth-specific-banks-failure-of-window-heredity.md) shows why keeping the horizon-selection mark matters. This is a guard-transversal statement, not an assertion that every abstract transversal can be realized.

## A strict prefix/suffix split at 677

In fact *every* full-bank 18-return survivor hits all residues at 677 on its 17-return **suffix**. There are three independent single-guard explanations: the unique suffix phase at 677 is 117, whereas the unique 18-return phases at 463, 467 and 691 are respectively 233, 361 and 628. Against the 677 suffix this empties exactly block 83, 63 and 56, respectively, counting choice blocks from 1 in the full word. The prefix, by contrast, can pass 677: the displayed witness in the replay does so at phase 117 and passes every one of the 355 individually permissive new primes up to 3241. By the transversal result its prefix must then hit every residue at both 541 and 593. A prefix passing 677 does not imply a suffix passing 677, even with the same number of return slots.

## Replay

After regenerating `blocks` with the pinned five-block compiler, the following computes capacities from *all* phases and checks the joint obstructions without enumeration of physical word tuples. Clear only the bit corresponding to an actual endpoint hit. Independent block choices give the phase box; a joint phase choice is viable exactly when every coordinate retains a bit. Since none of the tested primes divides 60,060, the phase orbit runs through the whole field; all have some zero phase, so the scan up to one orbit is exact.

```js
const D=blocks.filter(B=>B.length>1).map(B=>B.length), C=60060;
function prep(p){
 const a=Array.from({length:p},()=>blocks.map(B=>(1<<B.length)-1)),f=new Uint8Array(p);
 blocks.forEach((B,i)=>B.forEach((O,c)=>{for(const o of O)a[(p-o%p)%p][i]&=~(1<<c);}));
 a.forEach((r,i)=>{f[i]=Number(r.every(Boolean));});
 const max=Math.max(...a.map((_,r)=>{let j=0;while(j<p&&f[(r+C*j)%p])j++;return j;}));
 return {p,max,a,f};
}
function boxes(o,m){
 const {p,a,f}=o,out=[];
 for(let r=0;r<p;r++){
  const v=[];let yes=true;
  for(let j=0;j<m;j++){const k=(r+C*j)%p;if(!f[k]){yes=false;break;}a[k].forEach((x,i)=>{if(blocks[i].length>1)v.push(x);});}
  if(yes)out.push([r,v]);
 }
 return out;
}
const CERT=[[6,[199,223]],[7,[199,241,263]],[11,[331,353]],[12,[283,359]],[14,[397,587]],[17,[467,541,677]],[17,[463,593,677]],[26,[709,757]]];
function test(m,P){
 const data=P.map(prep), B=data.map(o=>boxes(o,m));
 function go(j,a){
  if(j===B.length)return true;
  return B[j].some(([r,b])=>{const z=a.map((x,i)=>x&b[i]);return z.every(Boolean)&&go(j+1,z);});
 }
 if(B.some(L=>!L.length)||go(0,Array.from({length:5*m},(_,i)=>(1<<D[i%5])-1)))throw Error("obstruction");
 return [m,P,data.map(x=>x.max),B.map(L=>L.map(x=>x[0]))];
}
const expected=[[7,6],[7,7,7],[11,11],[12,12],[14,14],[18,17,17],[18,17,17],[26,26]];
CERT.forEach((e,i)=>{
 const [, ,max]=test(...e);
 if(max.join()!==expected[i].join())throw Error("capacity");
});

const W18=[2,96,0,12,24,72,17,0,14,7,12,75,78,12,36,6,72,0];
function firstPhase(W,p){
 const seen=new Uint8Array(p);
 W.forEach((n,j)=>{
  const a=[];for(let k=4;k>=0;k--){a[k]=n%D[k];n=Math.floor(n/D[k]);}
  let k=0;
  blocks.forEach(B=>B[B.length>1?a[k++]:0].forEach(o=>{seen[(p-(C*j+o)%p)%p]=1;}));
 });
 return seen.indexOf(0);
}
const primes=[];
for(let p=2;p<=3241;p++)if(primes.every(q=>p%q))primes.push(p);
let n18=0;
for(const p of primes.filter(p=>p>13))if(prep(p).max>=18){
 ++n18;
 if(firstPhase(W18,p)<0)throw Error("18 witness");
}
if(n18!==355||firstPhase(W18.slice(0,17),677)!==117||firstPhase(W18.slice(1),677)!==-1)throw Error("window");
const [[r677,A]]=boxes(prep(677),17);
if(r677!==117||boxes(prep(677),17).length!==1)throw Error("677 phase");
for(const [p,r,k] of [[463,233,83],[467,361,63],[691,628,56]]){
 const R=boxes(prep(p),18);
 if(R.length!==1||R[0][0]!==r)throw Error("18 phase");
 const B=R[0][1];
 if(A.flatMap((x,i)=>x&B[i+5]?[]:[i+6]).join()!==String(k))throw Error("suffix conflict");
}
```
