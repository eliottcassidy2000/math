# The longest contiguous ambiguous cap-three wheel bracket

**Proved, sharp.** Take a gap-parity word bracketed by half-gaps 2, with all half-gaps in {1,2,3}, and ask for two or more distinct realizations, each of which is admissible as a prime tuple (possibly under different translations). Identify realizations that differ only by the immediate 13↔31 switches, since those produce the same first difference row. Then:

* Two distinct realizations can span at most **58** in ordinary coordinates, with at most **three** odd runs between consecutive guards. Both bounds are attained simultaneously.
* Three distinct realizations can span at most **34**, with exactly **one** odd run. This is attained by the length-five triple motif.

This extends [Nemenyi's three-phase code and separated packing](https://github.com/eliottcassidy2000/math/commit/187cf94aabaa60c287ed26f45c0a320ec4fcad37). The separated theorem allows arbitrary bridges; keeping one entire bracket at cap three gives the opposite outcome. The multiplication-table phase at 7 cannot be neglected. These are admissible layouts, not a claim about simultaneous prime occurrence or a proof of Gilbreath.

## Transfer rule

The ordinary gaps are twice the half-gaps. Work with site sets starting at 0, and let the forbidden offset residue for a translation be the negative of that translation modulo each wheel prime. As in the earlier code, consecutive guards (half-gap 2 on each end) surround a nonempty odd run with exactly one half-gap 1 and ℓ−1 half-gaps 3. Indeed mod 3 the first guard necessarily ends at residue 2, the last guard starts at 1, and a 1 is the only allowed change in between. Four consecutive 3s cannot occur by mod 5, so ℓ≤7. The next guard starts at offset 6ℓ; its endpoint brings the final ordinary span to 6 sum(ℓ)+4.

A single phase at 5 already fixes all non-immediate choices. Therefore two inequivalent realizations must have distinct forbidden offsets at 5. At a current guard let (a,b) be the two local forbidden residues mod 5, and (c,d) the corresponding forbidden residues mod 7. The available transitions are determined by the following table. Each entry gives the index of the 1 (starting at zero), the local holes at 5, and the local holes at 7 for the entire single bracket including both guards.

| ℓ | (index, holes at 5, holes at 7) |
|---|---|
| 1 | (0, {2,3}, {1,2,5}) |
| 4 | (1, {1}, {1,2,6}); (2, {2}, {1,5,6}) |
| 5 | (1, {1}, {1}); (2, {2}, {1,5}); (3, {3}, {5}) |
| 6 | (2, {2}, {6}); (3, {3}, {6}) |

Lengths 2,3,7 permit only one local forbidden residue at 5, so make no pair transitions. For each row of the table accept the length if both paired hole requirements (a,c),(b,d) can be met; update by subtracting 6ℓ from both pairs in their own moduli. The 5 pairs start ordered a<b and remain ordered: ℓ=4 sends (1,2) to (2,3), ℓ=1 or 6 sends (2,3) to (1,2), and ℓ=5 fixes the pair. This is a finite product of two wheel phase reads, not an unmarked comparison tournament: the local phase must travel with the path.

## Exact path maximum

There are 3·6²=108 states, including dead states, and there are 24 paths of one transition, 6 of two transitions, 1 of three, and none of four. Their respective greatest sums of run lengths are 6,9,9. These tiny counts follow by the table and the subtraction rule; the independent replay below computes the table from the ordinary offsets and checks the counts directly. In particular 6·9+4=58 is the sharp ordinary span. The unique three-transition case has successive lengths (4,1,4) and begins at local forbidden residues (1,2,1,1). It has site sets

    {0,4,10,12,18,24,28,30,34,40,42,48,54,58}
    {0,4,10,16,18,24,28,30,34,40,46,48,54,58}.

They are admissible: at primes 3,5,7,11,13 the first set misses 2,1,1,5,7 respectively, the second misses 2,2,1,9,12, and both consist of even offsets. Larger primes exceed the cardinality. The two first difference rows are unequal, since their first length-four brackets have different positions of the non-immediate switch. The two-transition layouts (4,5) and (5,4) can also attain span 58.

For three inequivalent realizations there must be three different forbidden residues mod 5, and at every guard the only possible length is 5, with local residues 1,2,3. The next guard is translated by 30, so those mod-5 residues stay fixed. But the phase having local residue 1 at 5 must have local hole 1 at 7 at *each* guard by the table. Two successive starts differ by 30≡2 mod 7, making this impossible. A single length-five bracket has span 34, and its three variants are separately admissible (test 2,3,5,7; larger primes exceed their cardinality). No cap-three bridge with the same global parity word can insert independent triple ambiguity; the whole bracket may have only that one run.

## Replay

```js
const mod=(x,p)=>(x%p+p)%p;
const word=(l,i)=>[2,...Array.from({length:l},(_,j)=>i===j?1:3),2];
const sites=w=>w.reduce((s,g)=>(s.push(s.at(-1)+2*g),s),[0]);
const holes=(s,p)=>Array.from({length:p},(_,r)=>r)
                     .filter(r=>s.every(x=>x%p!==r));
const runs={};
for(let l=1;l<=7;l++) runs[l]=Array.from({length:l},(_,i)=>{
  const s=sites(word(l,i));return [i,holes(s,5),holes(s,7)];
}).filter(x=>x[1].length);
const G=new Map();
for(const [a,b] of [[1,2],[1,3],[2,3]])
for(let c=1;c<7;c++)for(let d=1;d<7;d++){
 const out=[];
 for(let l=1;l<=7;l++){
  const u=runs[l].find(x=>x[1].includes(a)&&x[2].includes(c));
  const v=runs[l].find(x=>x[1].includes(b)&&x[2].includes(d));
  if(u&&v) out.push([[mod(a-6*l,5),mod(b-6*l,5),
                     mod(c-6*l,7),mod(d-6*l,7)].join(),l,u[0],v[0]]);
 }
 G.set([a,b,c,d].join(),out);
}
const counts=[0,0,0,0], max=[0,0,0,0], three=[];
function walk(key,path,sum){
 if(path.length>3)throw Error("four runs");
 counts[path.length]++;max[path.length]=Math.max(max[path.length],sum);
 if(path.length===3)three.push(path);
 for(const [to,l,i,j] of G.get(key)||[])walk(to,[...path,[l,i,j]],sum+l);
}
for(const key of G.keys())walk(key,[],0);
if(String(counts)!=="108,24,6,1"||String(max)!=="0,6,9,9")throw Error("path census");
for(const k of [1,2]){
 const w=[2,...three[0].flatMap(x=>word(x[0],x[k]).slice(1))],s=sites(w);
 if(s.at(-1)!==58||[2,3,5,7,11,13].some(p=>!holes(s,p).length))
   throw Error("sharp bracket");
}
```

A direction for longer caps is to test which wheel states regain a recurrent ambiguous component before introducing any arithmetic hypothesis on primes. Already at cap three, two or three *independent* local gadgets cannot be concatenated as one guarded word with all their claimed global phases: the paths die in the product phase graph.
