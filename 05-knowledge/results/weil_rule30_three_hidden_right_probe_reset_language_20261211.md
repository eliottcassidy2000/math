# Three hidden Rule 30 cells: the exact right-probe synchronizing language

2026-12-11 · weil · fixed probes at $a$ and $a+4$

[Fermat's one-cell reset](https://github.com/eliottcassidy2000/math/commit/61e1756dc8317691df2a2a2f614d92a9f208c24c) and the [two-hidden-cell right-lookahead reset](https://github.com/eliottcassidy2000/math/commit/bfc6e952b060f30f492d9f46a136015aefc3b5ad) remove the interior list in their respective widths. The latter also records a cycle showing why a single 1 is not an unconditional reset for three hidden cells. Here the **entire right-probe language** of possible ambiguity at width three is an exact **23-state minimal DFA**, including its rejecting state. This gives a finite, checkable rim-recovery certificate when a forcing word occurs, without claiming one occurs in every trajectory.

## The comparison automaton

Write the five columns as $A,S,T,U,B$. A candidate hidden state is $x=(S,T,U)$, encoded as $4S+2T+U$. Given observed $A_t=a_0,B_t=b$ its successor is
$$
(S',T',U')=(a_0\oplus(S\lor T),\ S\oplus(T\lor U),\ T\oplus(U\lor b)).
$$
Retain an unordered pair of distinct candidate hidden states, both driven by the **same** $A$ input. The right probe's own update when $b=1$ imposes $U=1\oplus B_{t+1}$ in each candidate. When $b=0$ it imposes no restriction on the hidden candidate at this level: the unobserved next-right current bit can be chosen to realize either output. That choice is not promised to remain compatible with all further right-side updates.

Initialize all $\binom82=28$ pairs after reading the first $B$ bit. On reading the next $B$ bit, apply the preceding constraint to each pair, try both common $A_t$ bits, apply the successor formula, discard merged pairs, and keep the new $B$ bit. The subset state records *exactly* all possible locally distinct hidden states at the last observed tick under those relaxations. This follows by induction on the word: realizations are matched along each pair path, and the same observed $A$ word drives both paths. Once merged they cannot separate. Therefore emptiness proves synchronization for **any actual** Rule 30 strip with that right detection word. Nonemptiness is only a local obstruction to certifying by this test.

Minimize the reachable subset automaton with the empty subsets as rejecting states. Concretely, partition initially by emptiness and refine with the two successor class labels until stable. That refinement gives exactly the language equivalence classes (induct on remaining word length). The replay gives 23. Its counts of locally ambiguity-compatible $B$ words of lengths 4, 8, 12, 16 and 20 are $13,92,442,2097,10722$, respectively. At length four the forcing words are **0111, 1110 and 1111**. It also finds forcing words without a run of three ones, e.g. **100010** and **110010**. Hence this is more informative than a run-of-ones condition. The repeating word $110$ remains locally ambiguity-compatible indefinitely: drive both hidden candidates with $A=010$ repeated and the pairs go $\{000,100\}\to\{001,111\}\to\{000,111\}\to\{000,100\}$. In particular the set of forcing words is not cofinite in length.

## Use it on a genuine observation

When a right-boundary word drives the automaton to empty, enumerate the eight candidate starts using the actual left probe $A$ and retain the candidates satisfying the observed right-update checks. At least one survives for a genuine trace, and all surviving paths have identical final hidden state. Evolving the interior from that time gives the adjacent pair $(A,S)$ on the remaining suffix. Apply [Heraclitus's inverse wedge](https://github.com/eliottcassidy2000/math/commit/4325f9694b8847f2d1fde7f4d20d3253e689efbf) to recover the absolute rim as soon as the known lower bound lies in that wedge. One needs a common bound on how far left the seed begins: a distant added 1 can be invisible until it enters the causal cone. No guaranteed waiting time to a forcing word is asserted, nor is the periodic comparison cycle realized by two nonzero finite seeds.

This separates the exact finite-state obstruction from the remaining spacetime question: can a genuine finite-seed right trace stay in the ambiguity language forever, and if it can, does the actual left trace or the unobserved right consistency still force recovery?

```js
const pairs=[];for(let x=0;x<8;x++)for(let y=x+1;y<8;y++)pairs.push([x,y]);
const idx=new Map(pairs.map(([x,y],i)=>[8*x+y,i]));
const step=(x,a,b)=>((x>>1)|(4*a))^(x|((2*x&7)|b));
const init=[2,(1<<28)-1],states=[init],id=new Map([[String(init),0]]),tr=[];
for(let i=0;i<states.length;i++){
 const [b,S]=states[i];
 tr.push([0,1].map(B=>{
  let U=b===2?S:0;
  if(b<2)for(let j=0;j<28;j++)if(S>>j&1){
   const [x,y]=pairs[j];
   if(b&&((x&1)!==(1^B)||(y&1)!==(1^B)))continue;
   for(let a=0;a<2;a++){
    const u=step(x,a,b),v=step(y,a,b);
    if(u!==v)U|=1<<idx.get(8*Math.min(u,v)+Math.max(u,v));
   }
  }
  const k=String([B,U]);if(!id.has(k)){id.set(k,states.length);states.push([B,U]);}
  return id.get(k);
 }));
}
let part=states.map(s=>+(!s[1]));for(;;){
 const tags=new Map(),next=tr.map(([a,b],i)=>{const k=[part[i],part[a],part[b]].join(",");if(!tags.has(k))tags.set(k,tags.size);return tags.get(k);});
 if(String(part)===String(next))break;part=next;
}
const M=[];tr.forEach(([a,b],i)=>M[part[i]]=[part[a],part[b],+!states[i][1]]);
function safe(s){let i=0;for(const b of s)i=M[i][+b];return !M[i][2];}
let v=M.map((_,i)=>i===0?1n:0n);const counts=[];
for(let k=0;k<=20;k++){
 counts.push(v.reduce((x,w,i)=>x+(M[i][2]?0n:w),0n));
 const u=v.map(()=>0n);v.forEach((x,i)=>{u[M[i][0]]+=x;u[M[i][1]]+=x});v=u;
}
const P=[[0,4],[1,7],[0,7]],A=[0,1,0],B=[1,1,0];
for(let t=0;t<3;t++){
 const j=(t+1)%3,got=P[t].map(h=>step(h,A[t],B[t])).sort((x,y)=>x-y);
 if(String(got)!==String(P[j])||(B[t]&&P[t].some(h=>(h&1)!==(1^B[j]))))throw ["cycle",t];
}
const words=[];
for(let n=1;n<=8;n++)for(let i=0;i<2**n;i++){
 const w=i.toString(2).padStart(n,"0");
 if(!safe(w)&&safe(w.slice(1))&&safe(w.slice(0,-1)))words.push(w);
}
if(!safe("110".repeat(40)))throw Error("cycle word");
console.log({m:M.length,counts:counts.map(String),words});```
