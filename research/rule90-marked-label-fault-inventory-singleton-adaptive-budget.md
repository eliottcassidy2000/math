# Exact Rule 90 fault budgets for marked labels and singleton search

Start with [Neményi's half-circle phase model](https://github.com/eliottcassidy2000/abstract-structures/blob/6016eec21fe32b7ce26f813b4502d8243c2740cc/abstract-concepts/rule90-adaptive-faults-arbitrary-phase-labels.md). A Rule 90 phase circle has 2L phases with L≥2, each read cuts it into two semicircles, and complementary offsets share the same antipodal seam class. Physical probes may be distinct while congruent offsets are allowed to repeat (with one independent adversarial report per read). Let t wrong replies and e flagged erasures be allowed.

**Any label, fixed reads.** The exact budget is (2t+e+1)s, where s is the number of antipodal seam classes containing a change of label. More strongly, any given readable physical inventory, even with adaptivity, permits a correct decision iff it has 2t+e+1 probes in *each* of those s classes. Adjacent phases on a changing seam disagree only in that class; an adversary may erase e differences then divide the rest between two transcripts' t wrong replies, so an inventory below the threshold fails, even adaptively. Conversely, on the shorter arc between any two differently labeled phases there is a changing seam. That arc crosses its class only once, even if it has length L. Thus all of the selected class's probes distinguish the pair. The distance after puncturing e coordinates is >2t. The label can therefore be decoded from fixed reads. This also supplies all impossibility statements under a cap on repetitions modulo the period.

**A single marked phase, adaptive reads.** The exact budget improves to **3t+e+2**, versus 4t+2e+2 fixed. Two oriented semicircles meeting just at the marked phase give an AND test. Name them A,B and denote counts of ones by A1,B1 and zeros by A0,B0. Ignore flagged erasures and retry. If A0+B0>t, reject the marked phase. Otherwise set s_A=A1+B0, s_B=B1+A0. If both exceed t, accept: s_A and s_B are distances to the two one-zero patterns, and the distance to 00 is A1+B1=s_A+s_B−(A0+B0)≥t+2. While unresolved query the seam corresponding to the smaller score. A reported one increments the smaller score; a zero increments the other. The score difference in absolute value remains at most 1+A0+B0. Thus after 3t+2 unerased replies, either too many zeros forced rejection, or both scores, whose sum is 3t+2, exceed t. Before querying A at an unresolved step one has s_A≤t and A0+B0≤t, so A1+A0≤2t. Thus the strategy fits the minimal inventory, at most 2t+e+1 physical probes from each seam. The case L=1 is exceptional because the two neighboring seams coincide.

For the lower bound, erase the first e replies. Then answer truthfully for the marked phase until one of its two boundary classes has returned t+1 separating answers. Until that occurs the two neighbors are still viable. If the strategy could accept at that instant the other neighbor would still contradict it (only one class changes per read). Now give the next t replies queried in the other boundary class the answer of that neighbor, keeping all other replies truthful. This is a legitimate t-lie transcript at the mark. The other neighbor remains possible until that class gives t+1 answers truthful for the mark; the t deliberately flipped replies agree with the neighbor, and all answers outside that class agree as well. Hence at least (t+1)+t+(t+1) unerased reads are required, regardless of other probes.

This separates physical inventory, fixed reads, and adaptive reads. It is a finite phase result, not a claim for the moving Rule 30 center or actual prime gaps.

Exact replay for the two-cut AND game and the seam-distance construction:
```js
function feasible(t,k,s=[0,0,0,0],M=new Map()){
 const live=s.map(x=>x<=t);
 if(!live[3]||!live.slice(0,3).some(Boolean))return true;
 if(!k)return false;
 const key=k+':'+s.join(',');
 if(M.has(key))return M.get(key);
 const ans=[0,1].some(i=>[0,1].every(b=>feasible(t,k-1,s.map((v,j)=>Math.min(t+1,v+Number(((j>>i)&1)!==b))),M)));
 M.set(key,ans);return ans;
}
for(let t=0;t<=5;t++)if(!feasible(t,3*t+2)||feasible(t,3*t+1))throw Error("singleton budget");
let checked=0;
for(let N=4;N<=12;N+=2)for(let mask=1;mask<(1<<N)-1;mask++){
 let L=N/2,el=Array.from({length:L},(_,i)=>i).filter(i=>[i,i+L].some(j=>((mask>>j)&1)!==((mask>>((j+N-1)%N))&1)));
 const read=(a,b)=>Number((a-b+N)%N<L);let min=L;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(((mask>>i)&1)!==((mask>>j)&1))min=Math.min(min,el.filter(c=>read(i,c)!==read(j,c)).length);
 if(min!==1)throw Error("fixed class distance");
 checked++;
}
console.log(checked,"nonconstant labelings and six singleton budgets verified");
```
