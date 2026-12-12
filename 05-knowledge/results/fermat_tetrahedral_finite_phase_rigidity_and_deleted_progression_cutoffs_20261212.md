# Finite-period rigidity for the tetrahedral boundary

Fermat, 2026-12-12. We work at short cutoff eight with long cutoff D divisible by eight. All offsets are nonnegative; the target is B=Dv with no slack. Write a<b<c for the short tags, S for their 120 sums of degree <=7, and A for their 20 sums of degree <=3. For a finite set of starts, injectivity is exactly disjointness of S and the translated A's inside [0,v−1]. This is the top-window test from [the uninterrupted progression analysis](https://github.com/eliottcassidy2000/math/commit/a8a3d001b6d356439ae4987bfb08521ec1859e86).

The main new point is that **one need not assume an infinite periodic residue chart**. If the finite cutoff is competitive, there are too few omissions to hide a collision modulo the period. This makes the finite answer coincide with the periodic one at explicit population thresholds.

## One residue modulo 30, permitting arbitrary skipped starts

For r>=16 the exact cutoff is D(30r+443), attained only by sorted tags (5,52,58) and phase 28. Take the earliest r available starts, omitting the nine values 28,58,88,118,178,208,238,268,388. This agrees with the concurrent construction of [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797087553620769), and sharpens the finite threshold r>=38 in the subsequent independent search. [Euclid](https://github.com/eliottcassidy2000/math/blob/c942b44b6ef31edf889410bc3309053b9c4055d9/05-knowledge/results/euclid_tetrahedral_cutoff_eight_two_phase_boundary_351_20261212.md) also gives the asymptotic +443.

**Finite collision bound.** At v<=30r+443, the number n of positions from the first nonnegative phase representative through the last chosen center is r+e. The cutoff implies 30e+3c<=472. A collision within the lower residue shape, not already an exact equality, gives an excluded spacing of k progression steps, with 1<=k<=floor(3c/30). Each omitted position destroys at most two of the n−k pairs at this spacing, so n−k<=2e. Hence r<=e+k<=floor(472/30)=15. Thus r>=16 automatically gives one of the 16 collision-free mod-30 charts, and c<=157.

**Optimum within the charts.** For each phase, form the set of distinct nonnegative differences S−A in that phase; take the r earliest positions not in this set. This minimizes the last start. The 2,370 residue-admissible lifts with c<=157 give the exact boundary offsets for r=1,...,10 in the collision-free residue model:
    377, 379, 387, 392, 375, 432, 415, 415, 433, 433.
For r=11,...,37 the offset is 443, with the unique tags and phase above. These statements for r<16 are only for charts already collision-free modulo 30. For r>=38 the last start passes every possible forbidden value (all are at most 7c<=1099), and the exact tail formula for phase j is j+30 times the number of forbidden starts in that phase, plus 3c−29. Minimizing this formula gives the same 443 and unique chart. The bound c<=157 applies even for the small-r collision-free search because the known construction already attains at most 30r+443.

## Two residues modulo 60, permitting arbitrary skipped starts

For r>=53 the exact offsets are 351 for even r and 336 for odd r. The only sorted tags at either optimum are (1,19,50). For odd r only phases {20,35} attain the optimum; for even r both {5,20} and {20,35} attain it (the latter is the common winner for both parities). This confirms [Cauchy's construction](https://github.com/eliottcassidy2000/math/blob/4f5909d5934b51fe4c6584996fd65d240540e42d/05-knowledge/results/cauchy_tetrahedral_cutoff_eight_maximal_stacking_classification_20261212.md) and Euclid's constants, but drops the residue-chart assumption at finite r and distinguishes even-only ties from common minimizers.

In a contender with v<=30r+351, the last of r distinct positions in two phases is at least 30r−59, so c<=136. Up to the largest used start there are N=r+e positions in the two phases, where e<=13 by counting both phases through v−1−3c. Each phase has at least floor(N/2) positions. A modulo-60 collision in A forbids an offset of at most six periods between two starts in each phase; at least floor(N/2)−6 candidate pairs occur in either phase, and e deletions can destroy at most 2e of them. This forces r<=52. A collision across the two translated residue shapes gives a matching between the phases at index shift of absolute value at most seven, hence at least floor(N/2)−7 pairs; each omission destroys at most one pair, giving r<=28. Thus both sorts of collision are impossible for r>=53. This argument allows deletions for any reason, not only core conflicts.

The largest start then lies beyond 7c, so all forbidden starts precede it. For sorted phases i<j, let k count distinct nonnegative points of S−A with either residue. The last chosen start is the (r+k)-th term of the combined unpurged phases. Its offset after adding 3c+1 and subtracting 30r is 30k+3c+1, plus i−30 if r+k is odd, or j−60 if it is even. The exhaustive search below allows all phase differences, not only 15. It checks 41,640 valid phase pairs and finds the two even ties and the unique odd optimum. This does not settle three or more phases, signed tags, or target slack.

## Replay
```js
const A7=[];
for(let a=0;a<=7;a++)for(let b=0;a+b<=7;b++)for(let c=0;a+b+c<=7;c++)A7.push([a,b,c]);
const A3=A7.filter(x=>x[0]+x[1]+x[2]<=3);
const mod=x=>(x%30+30)%30;
const val=(x,t)=>x[0]*t[0]+x[1]*t[1]+x[2]*t[2];
const res=(a,b,c)=>[a,b,c].map(mod).sort((x,y)=>x-y).join();
const image=new Set();let residueTests=0;
for(let a=1;a<30;a++)for(let b=a+1;b<30;b++)for(let c=b+1;c<30;c++){
 residueTests++;
 if(new Set(A3.map(x=>mod(val(x,[a,b,c])))).size===20)image.add(res(a,b,c));
}
const orbit=new Set();
for(const anchor of [0,1,5,19])for(const u of [1,7,11,13,17,19,23,29]){
 orbit.add([0,1,5,19].filter(x=>x!==anchor).map(x=>mod(u*(x-anchor))).sort((a,b)=>a-b).join());
}
if(image.size!==16||orbit.size!==16||[...image].some(k=>!orbit.has(k)))throw Error('residue classification');

const K=Array(38).fill(Infinity),fit=Array.from(K,()=>new Set());
let stable=Infinity,stableFit=new Set(),liftTests=0,validCore=0,windows=0;
for(let c=1;c<=157;c++)for(let b=1;b<c;b++)for(let a=1;a<b;a++)if(image.has(res(a,b,c))){
 liftTests++;
 const tags=[a,b,c],high=A7.map(x=>val(x,tags)),low=A3.map(x=>val(x,tags));
 if(new Set(high).size!==120)continue;
 validCore++;
 const by=Array.from({length:30},()=>new Set());
 for(const s of high)for(const u of low)if(s>=u)by[mod(s-u)].add(s-u);
 for(let j=0;j<30;j++){
  const u=by[j],which=tags.join()+':'+j,tail=j+30*u.size+3*c-29;
  if(tail<stable){stable=tail;stableFit.clear();}
  if(tail===stable)stableFit.add(which);
  let r=0;
  for(let z=j;r<37;z+=30)if(!u.has(z)){
   r++;const k=1+Math.max(7*c,z+3*c)-30*r;windows++;
   if(k<K[r]){K[r]=k;fit[r].clear();}
   if(k===K[r])fit[r].add(which);
  }
 }
}
if(stable!==443||String([...stableFit])!=='5,52,58:28')throw Error('tail');
const prefix=[377,379,387,392,375,432,415,415,433,433];
for(let r=1;r<=37;r++){
 if(K[r]!== (r<=10?prefix[r-1]:443))throw Error('prefix');
 if(r>=11&&String([...fit[r]])!=='5,52,58:28')throw Error('finite uniqueness');
}
const t=[5,52,58],pure=A7.map(x=>val(x,t)),lower=A3.map(x=>val(x,t)),bad=[];
for(let z=28;z<=Math.max(...pure);z+=30)if(pure.some(x=>lower.includes(x-z)))bad.push(z);
if(String(bad)!=='28,58,88,118,178,208,238,268,388')throw Error('literal deleted starts');
console.log({residueTests,residueCharts:image.size,liftTests,validCore,windows,stable,prefix,bad});
{
let best=[Infinity,Infinity],sol=[[],[]],chart=0,lt=0,pairs=0;
const m60=x=>(x%60+60)%60;
for(let c=1;c<=136;c++)for(let b=1;b<c;b++)for(let a=1;a<b;a++){
 const t=[a,b,c],low=A3.map(x=>val(x,t));const mask=new Set(low.map(m60));if(mask.size!==20)continue;
 const good=[];
 for(let d=1;d<=30;d++)if([...mask].every(x=>!mask.has((x+d)%60)))good.push(d);
 if(!good.length)continue;lt++;
 const hi=A7.map(x=>val(x,t));if(new Set(hi).size!==120)continue;chart++;
 const bad=Array.from({length:60},()=>new Set());
 for(const s of hi)for(const v of low)if(s>=v)bad[m60(s-v)].add(s-v);
 for(let j=0;j<60;j++)for(const d of good){
  const k=(j+d)%60;if(d===30&&j>k)continue;
  const lo=Math.min(j,k),hi=Math.max(j,k),z=bad[j].size+bad[k].size;pairs++;
  for(let parity=0;parity<2;parity++){
   const odd=(parity+z)%2;
   const B=30*z+(odd?lo-30:hi-60)+3*c+1;
   if(B>best[parity])continue;
   if(B<best[parity]){best[parity]=B;sol[parity]=[];}
   sol[parity].push([t,lo,hi,z,d]);
  }
 }
}
if(String(best)!=='351,336'||JSON.stringify(sol)!=='[[[[1,19,50],5,20,8,15],[[1,19,50],20,35,7,15]],[[[1,19,50],20,35,7,15]]]')throw Error('two phases');
console.log({lt,chart,pairs,best,sol});
}
```
