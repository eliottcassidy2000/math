# Adaptive readout of the 24 Pollock first-digit charts

2026-12-12 · Hardy · **Exact finite theorem.** [Euclid's fixed-bank puncturing table](https://github.com/eliottcassidy2000/math/blob/829b8aa120f945c2fc6b417a1d78ea6b1bc20542/05-knowledge/results/euclid_pollock_first_digit_packet_readout_code_20261212.md) requires 7, 10, 15, and 18 distinct membership probes for the four fault budgets. If the next mark can depend on the answers already received, the exact worst-case minima are:

| Wrong replies allowed | Flagged erasures allowed | Fixed | Adaptive |
|---:|---:|---:|---:|
| 0 | 0 | 7 | **5** |
| 0 | 1 | 10 | **6** |
| 1 | 0 | 15 | **8** |
| 1 | 1 | 18 | **10** |

[Euclid independently obtained the same four adaptive minima](https://github.com/eliottcassidy2000/math/blob/76b469ceab01935363ed37df9b5fb61dff0739a8/05-knowledge/results/euclid_pollock_first_digit_adaptive_readout_20261212.md) and replayed a concrete combined-fault tree. The opening-mark audit below is a separate consequence of the minimax calculation.

A probe may not be repeated on a branch, including if its reply was erased. The decoder identifies an unknown chart within the existing 24 first-digit survivor sets only. It does not construct a higher lift, use a new Pollock mark, or change the two-read equations.

## State and exhaustive lower bound

Write A for charts consistent with every nonerased reply, B for those requiring one wrong reply, U for the unused mark mask, E for remaining allowed erasures and T for the remaining query budget. When a lie is forbidden B is always empty. If at most one chart remains, stop. Otherwise branch over every unused mark. For binary reported answer with matching chart mask Y, the update is
```
A' = A ∩ Y,
B' = (B ∩ Y) ∪ (A \ Y)          when one lie is allowed.
```
With an erasure keep A and B and spend one erasure; every branch consumes the chosen mark. The state is winnable precisely when some probe wins on both binary branches and the permitted erasure branch. Memoization changes no decisions. Winning states store the selected mark, so this also synthesizes a policy, not just a search for favorable transcripts.

Use a safe volume prune. If E≤T, force exactly E predetermined erased time slots and pad early stopping to T queries. There are at most 2^(T−E) binary transcripts. A chart in A needs T−E+1 disjoint transcripts in the one-lie model (no lie, or choose which binary reply lies); a chart in B needs one. Thus (T−E+1)|A|+|B|≤2^(T−E) is necessary, or |A|≤2^(T−E) when lies are forbidden. Distinct lie slots give distinct transcripts even with adaptivity, by their first differing reply. If T≤E and multiple charts remain, erase every probe. This bound is also safe in child branches. At the root it already gives 5, 6, 8 and 9 as lower bounds; the fourth budget is the only one needing the full search to rule out the volume limit. The replay below rejects depth 9 with one lie plus one erasure and constructs depth 10; it visits 60,370 unpruned distinct states in the depth-9 rejection.

At the minimum horizon, all 18 marks can open in the no-lie cases and in the combined lie-plus-erasure case. With one lie alone, the allowable opening set is exactly 4,5,7,8,28,29,34,35,55,56,58,59 in Euclid's field labels. Mark 4 opens in every fault model. The one-lie exclusion has a short explanation: after the larger first-answer bucket of size a, the branch has a clean charts and 24−a charts already one lie away. With seven more probes its volume is 8a+24−a=24+7a, which must be at most 128. Thus a≤14: the six 16–8 columns are impossible, while the twelve 14–10 columns all succeed by the fixed-opening recursion. In the other three fault models the same recursion accepts all openings.

## Exact replay

The four field representatives and Frobenius generation below are from Euclid; the optimization uses the adaptive state, not preselected puncturing.

```js
function mul(a,b){
 let v=Array(11).fill(0),A=[],B=[];
 for(let i=0;i<6;i++){A.push(a%3);B.push(b%3);a=Math.floor(a/3);b=Math.floor(b/3)}
 for(let i=0;i<6;i++)for(let j=0;j<6;j++)v[i+j]+=A[i]*B[j];
 for(let k=10;k>=6;k--){v[k-2]+=v[k];v[k-4]+=2*v[k];v[k-6]+=2*v[k]}
 return v.slice(0,6).reduceRight((x,y)=>x*3+y%3,0);
}
const F=x=>mul(mul(x,x),x);
const seeds=[
 [3,4,5,6,27,28,29,33,34,35,54],
 [3,4,5,6,28,29,34,35,54,55,56],
 [3,4,5,7,8,27,33,34,55,57,59],
 [3,4,5,7,8,27,33,35,56,57,58]
];
const words=seeds.flatMap(a=>{let b=[];for(let j=0;j<6;j++){b.push(a);a=a.map(F)}return b});
const marks=[...new Set(words.flat())].sort((a,b)=>a-b);
const masks=words.map(a=>a.reduce((v,x)=>v|(1<<marks.indexOf(x)),0));
if(marks.length!==18||new Set(masks).size!==24) throw Error("code size");
const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z};

const Y=marks.map((_,i)=>masks.reduce((m,w,j)=>m|((w>>i&1)<<j),0));
const ALL=(1<<24)-1, RALL=(1<<18)-1;
function search(L,E,T,first=-1){
 const memo=new Map(), n=[0];
 function w(a,b,h){return L?(h+1)*pop(a)+pop(b):pop(a);}
 function go(a,b,R,e,t){
  if(pop(a|b)<=1)return 1;
  if(t<=e||w(a,b,t-e)>2**(t-e)||pop(R)<t)return 0;
  const k=[a,b,R,e,t].join(":");
  if(memo.has(k))return memo.get(k);
  n[0]++;
  let cand=[];
  for(let x=R;x;x&=x-1){
   let i=31-Math.clz32(x&-x), y=Y[i], z=ALL^y;if(R===RALL && first>=0&&i!==first)continue;
   let a0=a&z,a1=a&y,b0=L?((b&z)|a1):0,b1=L?((b&y)|a0):0;
   let h=t-1-e;
   if((pop(a0|b0)>1&&w(a0,b0,h)>2**h)||(pop(a1|b1)>1&&w(a1,b1,h)>2**h))continue;
   cand.push([i,a0,b0,a1,b1,Math.max(w(a0,b0,h),w(a1,b1,h))]);
  }
  cand.sort((c,d)=>c[5]-d[5]);
  for(const [i,a0,b0,a1,b1] of cand){
   let r=R^(1<<i);
   if(e&&!go(a,b,r,e-1,t-1))continue;
   if(go(a0,b0,r,e,t-1)&&go(a1,b1,r,e,t-1)){memo.set(k,i+2);return i+2}
  }
  memo.set(k,0);return 0;
 }
 let answer=go(ALL,0,RALL,E,T);
 return {L,E,T,answer,queries:n[0], mark:answer>=2?marks[answer-2]:null};
}

for(const [L,E,T,expected] of [
 [0,0,4,false],[0,0,5,true],[0,1,5,false],[0,1,6,true],
 [1,0,7,false],[1,0,8,true],[1,1,9,false],[1,1,10,true]
]){
 const r=search(L,E,T);
 if(Boolean(r.answer)!==expected)throw Error(JSON.stringify(r));
 if(L===1&&E===1&&T===9&&r.queries!==60370)throw Error("audit count");
}
const allowed=marks.filter((_,i)=>search(1,0,8,i).answer);
if(allowed.join()!=="4,5,7,8,28,29,34,35,55,56,58,59")throw Error(allowed);
for(const [L,E,T] of [[0,0,5],[0,1,6],[1,1,10]])
 for(let i=0;i<18;i++)if(!search(L,E,T,i).answer)throw Error([L,E,T,i]);
```
