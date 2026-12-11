# One adaptive grouped read corrects any fixed number of lies: the exact budget

**Proved** for unrestricted supports of width 3<=r<=c and complete local-orbit reports over any nontrivial finite label group. In particular this allows noncommuting permutations. Fixed prefix, at most one adaptive read at the end, repeated reports allowed. No assertion about a prescribed raw polynomial or the fully adaptive optimum for t>=2.

This uses [the balanced fixed distance bank](fermat_grouped_fixed_distance_balanced_cyclic_reports_20261211.md) and extends [last-only grouped correction for one lie](https://github.com/eliottcassidy2000/math/commit/415a8149cb9dc7453c4114f3827e93e6d4dd4fce). Unlike [the last-only pair case](fermat_group_pair_multiple_lies_last_only_exact_20261211.md), several vertices can be genuinely indistinguishable in the prefix. The right invariant is the class of vertices with identical report incidence, not just its size.

## The exact number

For t>=2 lies the minimum total worst-case budget is

    ceil(2tc/r) + 1.

Together with the earlier one-lie theorem the same formula thus holds for every t>=1 at widths r>=3. The last report in the construction uses at most 1+ceil(r/(2t)) coordinates for t>=2 (or can be skipped). For r=c a full report repeated 2t+1 times gives the optimum; the stated narrow-tail refinement is for r<c only.

Let d=2t. In any putative fixed prefix, two states at distance <=d−1 would admit a common transcript spending at most t lies for one and t−1 for the other. The truth with a spare lie can imitate the other on the final query. A two-valued relative left shift realizes any cut, and a singleton cut is witnessed exactly as many times as its coordinate is read. Thus there are at least d incidences per coordinate before that last query and at least N=ceil(dc/r) prefix reports. A fully fixed protocol with no last read instead requires distance d+1, so cannot beat the stated budget.

## The locality lemma for balanced windows

For r<c, put vertices cyclically and use the N length-r windows of the fixed bank, with b_i=floor((i+1)N/c)−floor(iN/c) copies starting at i. A vertex's **star** is the set of actual report positions that contain it, including their distinct copies. Vertices with identical stars are twins.

An interval of l possible starts has at least floor(lN/c) total reports. Hence each star has at least d reports and gaps between positive starts are at most ceil(c/N) (when N>=c, all starts are positive). Except for (r,t)=(3,2), every cut of size d has a monochromatic run of length <r. Otherwise distinct boundary transitions have disjoint banks of crossing windows, giving at least 2floor((r−1)N/c)>d. To check strictness, for r>=4 the floor is at least floor(3d/4)>d/2 for even d>=4; for r=3 it is at least floor(2d/3)>d/2 for even d>=6.

Pick a vertex v in such a short run. All reports through v cross the cut, so its entire disagreement bank is the star of v. Delete that star. The starts of windows avoiding v occur in an ordinary linear arc; every two consecutive surviving positive starts have gap at most ceil(c/N)<=ceil(r/d)<r, so the avoiding windows overlap in a connected chain. Their union is exactly the complement of the twin class of v: a vertex absent from every avoiding window has its own star contained in the d-element star of v, and its degree is at least d. This chain is nonempty since N>d for r<c.

A star of size d<N contains a nonempty proper cyclic block of the positive starts. Its last start before the complementary block is determined by its star. Any twin vertex falls between this last start and the next positive start, so the class has size at most M=ceil(c/N)<=ceil(r/d). Repeated starts do not alter the statement, since all copies at a given start are either all present or absent from a star.

## From a cut to the full candidate list

After the fixed prefix, any two distinct candidate states disagree on exactly d reports; their entire t-lie allowances have been spent. Relative left shifts partition the coordinates. Coarsen to any nontrivial two-valued cut: its crossed reports are contained in the disagreement bank, so the size-d minimum forces equality. The locality lemma identifies that bank as the star of one twin class. The surviving overlapping chain then proves that the two candidates agree up to one common left shift everywhere outside that class.

For c>=7 we have c>3M, since N>=5 and M<=ceil(c/5). Fix a reference candidate, and normalize each alternative to agree with the reference outside its differing class. Two alternatives cannot differ from the reference in different twin classes A,B: when comparing those two, the locality lemma gives a third class C outside which they agree after a common shift. Since there is a vertex outside A∪B∪C, this shift must be the identity. But agreement would then fail on both A and B, which cannot fit inside C. Thus all alternatives agree with the reference away from one single class. Query every coordinate in that class plus one clean anchor. The complete local orbit fixes their relative labels without any ambiguity, and the answer must be honest. If only one state remains the query is unnecessary.

For the balanced-window cases c<7 with r<c, all starts are positive except at (c,r,t)=(6,5,2). With all starts positive the stars are distinct (a proper cyclic interval of starts determines the coordinate). In the exception the five selected supports each omit a distinct vertex, so again the stars are distinct. Thus all the size-d classes are singletons; there is a vertex outside any three classes because c>=4, giving the same argument.

## The width-three, two-lie repair

For (r,t)=(3,2) use all c cyclic triples once. A cut's crossed triples are the union of its nearest-neighbor transition set with a one-step shift of that set. A singleton crosses exactly three triples. Two transitions that are not adjacent cross four triples and are exactly a nonsingleton interval against its complement; four or more transitions cross at least five for c>=5 (at c=4 the only exception is alternating and crosses four).

Write c=3k+s, s=0,1,2. Add triples {i,i+k,i+2k} for 0<=i<k. If s>0 add one triple containing the s residual vertices and 3−s old vertices. These cost ceil(c/3) reports, giving N=ceil(4c/3) in all. Each vertex gets one more incidence. The shorter side of a two-transition cut is an interval of at most floor(c/2) vertices. It cannot contain an entire old spaced triple (their smallest covering arc has 2k+1 vertices). If it meets an old vertex it therefore crosses an extra triple, and if it consists only of residual vertices the extra residual triple crosses. At c=4 a direct check of the two-by-two cuts gives the same result: all four base triples already cross, and every additional triple crosses. Consequently every minimum cut isolates a singleton. The grouped final query can be a pair here. This special repair is why the balanced-window formula for the total survives even in the case where the unmodified window argument would not isolate ties.

## Finite replay

390 parameter choices through c=15 and t=6; 1,801,890 exact cuts and 3,779 minimum-cut localizations. The replay checks the report-position star itself, not only a numerical distance.

```js
function bank(c,r,t){
 let E=[],N=Math.ceil(2*t*c/r);
 if(r===c)return Array(N).fill((1<<c)-1);
 if(r===3&&t===2){
  for(let i=0;i<c;i++)E.push((1<<i)|(1<<((i+1)%c))|(1<<((i+2)%c)));
  const k=Math.floor(c/3);
  for(let i=0;i<k;i++) E.push((1<<i)|(1<<(i+k))|(1<<(i+2*k)));
  if(c%3===1) E.push((1<<(3*k))|3);
  if(c%3===2) E.push((1<<(3*k))|(1<<(3*k+1))|1);
  return E;
 }
 for(let i=0;i<c;i++){
  let S=0;for(let j=0;j<r;j++)S|=1<<((i+j)%c);
  for(let j=Math.floor(i*N/c);j<Math.floor((i+1)*N/c);j++)E.push(S);
 }
 return E;
}
let checks=0,instances=0,tied=0;
for(let c=4;c<=15;c++)for(let r=3;r<c;r++)for(let t=2;t<=6;t++){
 const E=bank(c,r,t),Hi=(1<<c)-1,star=Array.from({length:c},(_,i)=>E.map((s,j)=>s>>i&1?j:-1).filter(j=>j>=0).join(","));
 if(E.length!==Math.ceil(2*t*c/r))throw Error("size");
 for(let m=1;m<Hi;m+=2){
  const ids=[];for(let j=0;j<E.length;j++)if((E[j]&m)!==0&&(E[j]&m)!==E[j])ids.push(j);
  if(ids.length<2*t)throw Error("cut");
  if(ids.length===2*t){
   const k=ids.join(",");let G=0;for(let i=0;i<c;i++)if(star[i]===k)G|=1<<i;
   if((m&G)!==m&&((Hi^m)&G)!==(Hi^m))throw Error([c,r,t,m,G]);
   tied++;
  }
  checks++;
 }
 instances++;
}
console.log({checks,instances,tied});
```
