# Wheel 105 has no infinite clean ramp and exact defect density 4/105

Extend the [prime-wheel collar theorem](https://github.com/eliottcassidy2000/math/blob/283605aad07e51ee6a61720ababfbc34e6651741/research/gilbreath-clean-wheel-sharp-all-length-collars.md) to a product in which both endpoint projections are misleading. On D=105=3·5·7, keep a **single sign word** at every prime. A state (phase c, gap g, label a) takes a sign at phase d=c+1 and moves to (d,g+sd,a+g+sd), all residues modulo D. A label is bad if gcd(a,D)>1.

**Exact results.** The longest clean path has 69 transitions, or 70 clean labels. Each proper divisor of 105 admits a periodic clean path. Allow bad labels and let W_b be the maximum number of consecutive labels attainable with a budget of at most b bad labels, with both endpoints counted and no fixed entrance. Then for every b≥16,
```
W_b = 105 floor(b/4) + (70,88,122,140)[b mod 4].
```
The limiting minimum bad-label density is consequently **4/105**, not the **1/71** lower bound obtainable from just the longest clean run. This is a fixed unit-scale modular ramp problem. If the actual integer scale is coprime to 105 and the prime labels are larger than 7, a long all-prime ramp of this particular sign-step type cannot occur. It does not exclude other scale branches or prove Gilbreath.

## A short certificate for failure of CRT gluing

The mod-15 time-lift has 1,800 clean states. Iteratively peel states with no successor or no predecessor. The remaining 30 states form a single cycle. Starting at (c,g,a)=(0,0,2) its allowable signs are
```
--++++--++++--*++----++----++*
```
where * is either sign because that step has size 0 modulo 15. This can be checked directly by the finite peeling algorithm, or by listing the three-coordinate states along the displayed cycle and then peeling its complement. Any cycle mod 105 would project into this mod-15 cycle. At each 15th step mark the phase modulo 210 and the mod-7 state (g,a), with a≠0. There are 14·42=588 marked states. Insert an edge only when all 15 labels in the ensuing block stay nonzero mod 7, using the forced signs except for the final *. There are 120 signed edges and this graph is acyclic, of longest directed length four. Thus no clean cycle mod 105 exists. Mod 21 and 35 do have recurrent cores (174 states of period 42 and 12,888 states of period 35 respectively), while mod 15 has the cycle just exhibited; the one-prime cases follow by projection. This certifies that projecting to *every proper divisor* cannot detect the obstruction.

At full resolution the clean graph has 529,200 states. Exactly four states sustain 69 transitions: (17,18,32), (17,18,73), (17,87,32), (17,87,73). At 70 transitions none survive. These statements can also be checked by the dynamic recurrence below at b=0, and the explicit 69-step word is
```
----++----++---++++--++++--+++----++----+++--++++--++++---++----++---
```
from (17,18,32) to (86,0,73). One bad label joining two good runs can support at most 79 good labels total (for example from the intermediate state (21,43,69) the maximal compatible lengths are 14 backward and 65 forward). The eventual density, however, needs the entire state vector across budgets.

## Certifying all budgets by one full-vector recurrence

Let F_b(x) be maximum path length in labels starting at state x with budget b; its value is zero if the starting label is bad and b=0. Otherwise a permissible starting label contributes one. On a bad state at b≥1, set F_b(x)=1+max_{x→y} F_(b−1)(y). On a clean state set F_b(x)=1+max_{x→y} F_b(y) after the bad rows have been computed: use the reverse topological order of the clean subgraph. Stopping at a disallowed next label is represented by a zero term. Absence of clean cycles makes the recurrence finite. Compute the complete vector, including bad states, for budgets 0 through 20. The exact componentwise equality is
```
F_20 = F_16 + 105·1.
```
For b≥1 the vector update commutes with adding a constant (initialization at b=0 is separate). Therefore this one equality forces F_(b+4)=F_b+105 for every b≥16; the four offsets follow from W_16,…,W_19. Checking only the scalar maxima would not justify the conclusion.

The lower bound on bad density follows by applying W_b to any finite segment with b bad labels. For attainability, a literal 210-step periodic word starting at (27,93,76) has eight bad labels per repeat, at positions 55,69,76,111,148,183,190,204 with zero-based indexing. This is obtained by following maximizing successors of the four-residue DP, and can be checked directly:
```
++---++++--++++--+++----++----+++--++++--++++---++---+-+++-+++----+---+++++---+++---++---+++---+++----+++--++---+-+++---++----+++--+++----++---+++-+---++--+++----+++---+++---++---+++---+++++---+----+++-+++-+---
```

### Exact replay

The following computes the full period certificate, with four rolling snapshots. The clean topology fails immediately if any cycle survives; both signed edges are counted even if they coincide at a zero clock phase. The last traversal reads an actual periodic witness directly from the equality, not a real or fractional relaxation.

```js
function audit() {
const D=105,Q=D*D,N=D*Q,u=Array.from({length:D},(_,x)=>+(x%3!==0&&x%5!==0&&x%7!==0));
const A=new Int32Array(N),B=new Int32Array(N),indeg=new Uint8Array(N),live=new Int32Array(N),dead=new Int32Array(N);let nl=0,nd=0;
for(let i=0;i<N;i++){
 const c=((i/Q|0)+1)%D,g=(i/D|0)%D,x=i%D;
 for(let s of [-1,1]){const h=(g+D+s*c)%D,a=(x+h)%D,j=(c*D+h)*D+a;(s<0?A:B)[i]=j;if(u[x]&&u[a])indeg[j]++;}
 if(u[x])live[nl++]=i;else dead[nd++]=i;
}
const top=new Int32Array(nl);let length=0;for(let k=0;k<nl;k++)if(!indeg[live[k]])top[length++]=live[k];
for(let k=0;k<length;k++)for(let j of [A[top[k]],B[top[k]]])if(u[j%D]&&--indeg[j]===0)top[length++]=j;
if(length!==nl)throw Error('clean cycle');
let old=new Uint32Array(N),cur=new Uint32Array(N);const W=[],snap=[];let hit=null;
for(let b=0;b<=32;b++){
 let max=0;
 for(let k=0;k<nd;k++){const i=dead[k];cur[i]=b?1+Math.max(old[A[i]],old[B[i]]):0;if(cur[i]>max)max=cur[i]}
 for(let k=nl-1;k>=0;k--){const i=top[k];cur[i]=1+Math.max(cur[A[i]],cur[B[i]]);if(cur[i]>max)max=cur[i]}
 W.push(max);
 if(b>=4){let prev=snap[b%4], delta=max-W[b-4], valid=true;for(let i=0;i<N;i++)if(cur[i]!==prev[i]+delta){valid=false;break;}
 if(valid){snap[b%4]=cur.slice();hit=[b-4,b,delta];break;}}
 snap[b%4]=cur.slice();
 [cur,old]=[old,cur];
}
let cycle=null;
if(hit){
 const [lo,hi,delta]=hit;
 let node=liveMin(),r=(hi-3)%4,stamp=new Map(),steps=[],states=[],good=0;
 while(!stamp.has(r*N+node)){
  stamp.set(r*N+node,steps.length);states.push(node);
  const bad=!u[node%D], rr=bad?(r+3)%4:r, d=bad&&r===(hi-3)%4?-delta:0;
  const target=snap[r][node]-1;
  const neg=snap[rr][A[node]]+d===target;
  if(!neg&&snap[rr][B[node]]+d!==target)throw Error('no edge');
  steps.push(neg?'-':'+');node=neg?A[node]:B[node];r=rr;
 }
 let pre=stamp.get(r*N+node);
 const to=(i)=>[i/Q|0,(i/D|0)%D,i%D];
 cycle={pre,period:steps.length-pre,miss:states.slice(pre).filter(i=>!u[i%D]).length,start:to(states[pre]),word:steps.slice(pre).join(''),bad:states.slice(pre).map((i,t)=>u[i%D]?null:[t,i%D]).filter(Boolean)};
}
function liveMin(){return top[0]}
return {W,hit,cycle};
}
const a=audit();
if(String(a.hit)!=='16,20,105'||a.W[0]!==70||a.cycle.period!==210||a.cycle.miss!==8)
 throw Error(JSON.stringify(a));
console.log(a);
```

Archive draws: the [lonely-runner seven-commensuration](https://github.com/eliottcassidy2000/math/commit/803b8d558ef8e6ada210987841ecdfaab766ba95) gives a contrast where the last modulus really decouples; the [delayed-tail guard SCC](https://github.com/eliottcassidy2000/math/commit/656cb3033994c54e128023f1b81a831761f5c3b2) suggests restricting a recurrent word before reading another factor; the [tournament reduction DAG](https://github.com/eliottcassidy2000/math/commit/50bef4f09720b4b6734b8694f4ae4f5601452f9c) separates reduction depth from mere state count. The new bound counts arithmetic defects of this specific ramp, not generic prime gaps.
