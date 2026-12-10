# Saturated outer layers: exact counts with the marks kept

[Euler proved the full three-layer count-vector feasibility criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796940164802379). Here we count the witnesses when the first and last layers attain h=floor(q/2); retaining their locations yields several different enumerators. The two exterior matchings are labeled, and the wrap is R(i)=i+1. Put P=R A M B with exterior matchings A,B and middle matching M. Then P=(RAB)(BMB). In all cases enumerated here RAB is one cycle. Conjugating the middle matching and testing chord interlacement in the cycle order gives the formulas.

## Even q=2h: complete census

* Equal exterior phases: for each fixed phase, the number of Hamilton middles with 2k dominoes is h/(h−k) · binom(h−k,k) when 2k<h, and zero at full occupancy. Odd sizes are impossible.
* Opposite exterior phases: precisely the empty middle works. Indeed the whole spectrum in this case is C=1+|M|.
  
For equal phases take A=B=E with edges (2i,2i+1). The phase-E chords stay short and isolated. Each opposite-phase edge, with start 2i+1, conjugates to (2i,2i+3). These chords interlace exactly for consecutive choices in the h-cycle; h=2 separately has two isolated chords. On a nonfull support the graph is a union of paths, invertible over F₂ precisely when each run has even size. Those runs are uniquely tiled by adjacent pairs. Thus such supports are ordinary size-k matchings of the h-cycle. The fully occupied interaction cycle is singular, since the all-ones vector is in its kernel, including h=2. For opposite phases take A=E and B=O. In the order of R E O the even site 2i has position 2i and the odd site 2i+1 has position 2i+3, all modulo q. After conjugation by O each edge in either phase joins adjacent positions. The chords of any conjugated matching are disjoint adjacent chords, so each contributes one null direction.

Thus at q=12 the counts summed over all exterior pairs, for n=0,2,4,6, are 4,12,18,0.

## Odd q=2h+1: equal gaps and directed odd gaps

An outer maximal matching leaves one unpaired vertex, its gap. Fix the first gap at q−1. Let the last gap be d−1 with directed displacement d modulo q.

* If d=0 (same gap), the number of Hamilton middles of size 2k is
  binom(h+1−k,k) − binom(h−1−k,k−2).
* If d=2j+1 in [1,q−2], the number of Hamilton middles of size 2k is
  binom(j+1−k,k).

Binomials with infeasible lower argument are zero; odd middle size is always impossible. These counts are per fixed pair of exterior matchings, not summed over gap translations. In particular gaps one step apart in the directed sense allow no nonempty Hamilton middle. For q=13 and d=11 the counts are 1,5,6,1 at middle sizes 0,2,4,6. Nonzero even gap displacements are not counted here.

For equal gaps use E on (0,1),…,(2h−2,2h−1). Under conjugation, the middle starts 1,3,…,2h−3 form the usual chain of length-three chords. The edge starts 2h−1 and 2h give the two end chords through gap 2h, one at each end of the chain. They cannot both be used because the original two edges touched. The remaining phase-E chords are isolated; the interaction graph on the h+1 allowable starts is the indicated path, with the endpoint incompatibility. Even occupied runs correspond to dimers on this path. Subtract those coverings occupying both ends; their two outer dimers are forced, leaving a path shorter by four. This proves the difference of binomials (the q=3 path of two candidates is excluded by its endpoint incompatibility and gives only the empty middle by direct inspection).

For directed odd d=2j+1, B agrees with A on the first j edges, leaves 2j unpaired, and uses pairs (2j+1,2j+2),…,(2h−1,2h) on its tail. The order of RAB is
 0,1,…,2j, 2j+2,2j+1, 2j+4,2j+3,…, 2h,2h−1.
All conjugated middle edges have adjacent positions except the starts 2h,1,3,…,2j−1 (for j=0 all are adjacent). In that list the interior odd starts i have endpoint positions (i−1,i+2), shortened to (i−1,i+1) at i=2j−1. The boundary start 2h has endpoints (2h,1). So their only crossings are along that listed path; the possible starts are physically disjoint. Every other selected chord would be isolated and prevent invertibility. Covering even runs uniquely by dimers gives the ordinary path binomial. This explains why rotating the last gap in a direction can cut most of the middle budget even though both outer counts are unchanged.

## Replay

Literal composition checks 15,344 pairs/triples for the complete even and equal-gap odd cases, and 14,082 for shifted odd gaps.

```js
function cn(n,k){if(k<0||n<k)return 0;let z=1;for(let j=1;j<=k;j++)z=z*(n+1-j)/j;return Math.round(z)}
function match(q){let out=[]; for(let m=0;m<1<<q;m++){
 const a=[];for(let i=0;i<q;i++)if(m>>i&1)a.push(i);
 if(a.some(i=>m>>((i+1)%q)&1))continue;
 out.push(a);
}return out}
let checks=0,top=[];
for(let q=4;q<=14;q++){
 let h=q>>1, M=match(q), F=M.filter(x=>x.length===h);
 let E=Array(h+1).fill(0),O=Array(h+1).fill(0);
 for(const a of F)for(const b of F)if(q%2===0||a===b)for(const m of M){
 let p=Array.from({length:q},(_,i)=>(i+1)%q);
 for(let j of [...a,...m,...b]){let k=(j+1)%q;[p[j],p[k]]=[p[k],p[j]]}
 let seen=new Set;for(let j=0;!seen.has(j);j=p[j])seen.add(j);
 if(seen.size===q)(a===b?E:O)[m.length]++;
 checks++;
 }
 for(let n=0;n<=h;n++){let k=n/2;let e=n%2?0:q%2?q*(cn(h+1-k,k)-cn(h-1-k,k-2)):n===h?0:Math.round(2*h/(h-k)*cn(h-k,k));
 let o=q%2?0:(n===0?2:0);if(e!==E[n]||o!==O[n])throw [q,n,e,o,E[n],O[n]]}
 if(q>=12)top.push([q,E,O]);
}
let shifted=0;
for(let q=5;q<=15;q+=2){
 const h=q>>1,M=match(q),F=M.filter(x=>x.length===h);
 const f=g=>F.find(x=>!x.includes(g)&&!x.includes((g+q-1)%q));
 for(let d=1;d<q;d+=2){
 const A=f(q-1),B=f(d-1),H=Array(h+1).fill(0);
 for(const m of M){let p=Array.from({length:q},(_,i)=>(i+1)%q);
 for(let i of [...A,...m,...B]){let j=(i+1)%q;[p[i],p[j]]=[p[j],p[i]];}
 let s=new Set;for(let i=0;!s.has(i);i=p[i])s.add(i);if(s.size===q)H[m.length]++;shifted++;}
 if(H.some((v,n)=>v!==(n%2?0:cn((d+1)/2-n/2,n/2))))throw [q,d,H];}
}
console.log({checks,shifted,top});
```
