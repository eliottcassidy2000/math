# The joint wheel gives an exact large-gap cost for a rank-matched collar

[Neményi's rank-collar estimate](https://github.com/eliottcassidy2000/math/blob/07e815d9a1caa1c6aa0e90b731dc4445ea098358/research/gilbreath_terminal_prime_collar_rank_skip_wheel_bound_20261214.md) bounds a residue-aligned genuine terminal run by splitting at gaps larger than the label modulus M. Its length bound can be replaced by an exact large-gap cost in a finite wheel model, using the actual starting residue and all small-prime constraints together. This is a necessary test on actual prime collars, not on their Gilbreath heights.

## The model and the longest-clean-run rule

Fix a periodic gap-residue word g₀,…,g_(h−1) with representatives in 1,…,M, a wheel W coprime to M, and length L in labels. Labels must be units mod W. An edge at index i has gap g_(i mod h)+M·t_i with t_i≥0. Charge 1 if t_i>0 and none otherwise. An uncharged edge is the deterministic residue transition r↦r+g_i mod W. A charged edge can go from any permitted residue to **any** permitted residue: pick the corresponding t_i modulo W with positive representative in 1,…,W. This statement is wheel-only; it does not realize the resulting labels as primes.

For a start label at absolute index i, let E(i) be the latest index reachable by an entirely uncharged interval, maximizing its initial residue. The interval from i+1 to E(i) is also uncharged and wheel-legal, so E(i+1)≥E(i). If E(i)=i, the inequality holds because the next index is itself available. The actual first residue can instead be fixed, using its own initial endpoint e₀. If a construction has used j paid edges and can reach at most index e_j, its next paid edge can start its new clean interval at most at e_j+1. Monotonicity bounds its subsequent reach by E(e_j+1). Equality is possible: take the next edge at e_j and pick the start residue of an optimal clean interval. Thus iterating e_(j+1)=E(e_j+1) gives the exact farthest endpoint under each budget. Stop as soon as the target is reached. In particular, where the base reaches a forbidden residue, the optimum may delay payment to the last possible edge, rather than make an earlier repair.

There are hW states (gap phase, label residue). Follow each deterministic clean edge and record the first forbidden residue, or infinite reach if a legal cycle occurs. A finite-state scan computes all lengths in O(hW) elementary state operations after the unit mask is known. Maximizing over the start residue at each phase gives E(i)−i, which depends only on i mod h. After the first payment, successive clean-run phases therefore follow a single map on h states. If every reach is finite, there is a preperiod and a cycle of ≤h states each. Summing the lengths on the cycle returns the exact large-gap budget for arbitrary L by skipping whole cycles; its cyclic ratio of paid edges to labels is also the exact limiting rate in this wheel model.

## Apply to an actual rank-matched collar

Use genuine primes p_j. A rank h alignment on retained genuine ranks a,…,b means p_j≡p_(j−h) mod M for a≤j≤b. On the expanded segment from **a−h through b**, the reduced gaps are h-periodic wherever two h-separated gap indices exist. The first h gaps in the lookback segment therefore determine the complete residue word of the collar (the phase at a is the same as at a−h). If all primes considered exceed the wheel primes, each actual gap is one of the model's gaps and all labels are units. The exact cost from the true initial residue is a lower bound for how many of the actual gaps exceed M. One can use either the genuine collar alone or the expanded segment, but the expanded bound counts lookback defects too.

For M=8 and h=2 the consecutive primes (67631,67651,67679,67699) align with the two-shift lookback beginning (67607,67619). The reduced gap word is (4,4). With fixed initial 67631 and wheel 3·5·7, the first gap cannot be the reduced 4 and each following clean run has at most two labels. At least two large gaps are forced (three occur), while the rank-shift length bound by itself forces none in this four-label collar. A separate synthetic example shows that **separate prime passes really lose information**: for M=8, periodic gap word (6,2,4,2,2), 48 labels and free starting residue, the strongest of wheels 3, 5 and 7 forces 9 payments; their joint wheel forces 14. All these counts are exact for their respective wheel models, not claims about how many consecutive primes realize a pattern. [Hardy's residue-only deletion floor](https://github.com/eliottcassidy2000/math/blob/655c7f926f9bd4cf331c0ad611f20d25133c67fa/research/hardy_gilbreath_greedy_residue_collar_omission_floor_20261214.md) minimizes omitted primes over actual prefixes; this theorem counts large gaps within a specified collar and does not replace that search.

The zero-overflow case agrees in method with [Parmenides's exact periodic wheel table](https://github.com/eliottcassidy2000/math/blob/b37ca8ee0d13bc5ee2b76da5694da926477ad6cd/research/gilbreath_prime_collar_exact_periodic_wheel_table_and_dickson_sharpness_20261214.md) and [Littlewood's dual-rank corridor bound](https://github.com/eliottcassidy2000/math/blob/7ae89a5cda2e707aaefddcff269c0f6909641e69/research/gilbreath_dual_rank_short_gap_corridor_exact_wheel_table_20261214.md). The new part here is the exact budget for an arbitrary positive number of large gaps. [Weil's integer stride variation](https://github.com/eliottcassidy2000/math/blob/43dde6b66bab808871eca52d4bdc205fe5dc38c1/research/weil_gilbreath_prime_collar_stride_total_variation_20261214.md) prices changes between plateaux even when their genuine gaps all exceed M, a distinct resource.

## Provenance and replay

- [August rational-base prefix atoms](https://github.com/eliottcassidy2000/math/blob/e85391cdd2337901d73ebfabb95a368f02430b3a/01-canon/theorems/THM-3848-rational-base-prefix-atom-tree-and-lonely-runner-separation.md) separate an exact renewable boundary chart from the unknown numerical Z-language. Here clean runs renew after paid edges, but wheel language cannot be substituted for primality.
- [October rational charge dynamics](https://github.com/eliottcassidy2000/math/blob/d7d706cdefff44023721176f7769c3912179e48e/05-knowledge/results/session35_dimensions_dualities_20261023/charge-dynamics/ELLIPTIC_CHARGE_DYNAMICS.md) checks whether a specified branch changes orbit observables before passing to a quotient. Here the start residue changes the initial horizon; later horizons depend only on position phase *because* a paid edge resets to any residue. No complex rotation theorem transfers.
- [Erdős–Straus terminal residue width](https://github.com/eliottcassidy2000/math/blob/f9225a499f6304394ddace014fb5b18925eb45ce/research/erdos_straus_terminal_residue_width_divisor_involution_and_pell_collisions.md) quotients the integer divisor witnesses by their actual residue images before counting. Here all positive lift sizes realize the same finite transition relation; the model forgets how big a paid edge is. Keeping the cheapest lift per residue would be needed to price numerical displacement rather than the number of overflows.
- [Atlas prime tags](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-prime-tags-and-all-subset-obstruction.md) keeps phase marks distinct from branch winners. This collar test does not determine a fold sheet, rule out all skipped histories, or prove Gilbreath.

The following replay checks 2,400 wheel instances against an independent full residue DP (1,832 with finite positive costs); it also checks the two displayed examples. A separate sieve checked 2,557 genuine aligned collars through 150,000 with L≥h and observed 547 stricter costs than the basic length bound. Enlarging to the lookback segment checked 29,271 alignments.

```js

const mod=(x,m)=>(x%m+m)%m;
function table(M,g,ps){
 const W=ps.reduce((a,b)=>a*b,1),h=g.length,N=h*W;
 const allowed=Array.from({length:W},(_,r)=>ps.every(p=>r%p));
 const dl=Array(N).fill(undefined), gray=new Uint8Array(N);
 for(let t=0;t<N;t++)if(dl[t]===undefined){
  let u=t,path=[];
  while(dl[u]===undefined&&!gray[u]){
   const j=Math.floor(u/W),r=u%W;
   if(!allowed[r]){dl[u]=0;break;}
   gray[u]=1;path.push(u);u=((j+1)%h)*W+mod(r+g[j],W);
  }
  let L=dl[u]??Infinity;
  while(path.length){const v=path.pop();dl[v]=++L;gray[v]=0;}
 }
 const B=g.map((_,j)=>Math.max(...dl.slice(j*W,(j+1)*W)));
 return {W,h,B,dl,allowed};
}
function eMin(M,g,ps,n,x=null){
 const {W,h,B,dl}=table(M,g,ps);
 let end=x===null?B[0]:dl[mod(x,W)],e=0;
 if(end===0)return Infinity;
 while(end<n){end+=B[end%h];e++;}
 return e;
}
function exhaustive(M,g,ps,n,x=null){
 const W=ps.reduce((a,b)=>a*b,1),R=Array.from({length:W},(_,r)=>r).filter(r=>ps.every(p=>r%p));
 let V=Array(W).fill(Infinity);
 for(const r of R)if(x===null||r===mod(x,W))V[r]=0;
 for(let i=1;i<n;i++){
  let Z=Array(W).fill(1+Math.min(...V));
  for(const r of R){const c=mod(r-g[(i-1)%g.length],W);Z[r]=Math.min(Z[r],V[c]);}
  for(let r=0;r<W;r++)if(!R.includes(r))Z[r]=Infinity;
  V=Z;
 }
 return Math.min(...V);
}
let seed=497;const rand=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>9)%m);
let count=0,nontrivial=0;
for(let i=0;i<2400;i++){
 const M=[4,8,16][rand(3)],h=1+rand(6),g=Array.from({length:h},()=>2*(1+rand(M/2)));
 const ps=[[3],[5],[3,5],[3,5,7]][rand(4)],n=1+rand(65),x=rand(3)?null:1+rand(120);
 const a=eMin(M,g,ps,n,x),b=exhaustive(M,g,ps,n,x);
 if(a!==b)throw Error(JSON.stringify({M,g,ps,n,x,a,b}));
 count++;if(Number.isFinite(a)&&a>0)nontrivial++;
}
console.log({count,nontrivial});

if(eMin(8,[4,4],[3,5,7],4,67631)!==2)throw Error("real collar");
const g=[6,2,4,2,2];
if(eMin(8,g,[3,5,7],48)!==14||Math.max(...[3,5,7].map(p=>eMin(8,g,[p],48)))!==9)throw Error("joint wheel");

const N=150000,A=new Uint8Array(N),p=[];
for(let j=2;j<N;j++)if(!A[j]){p.push(j);if(j*j<N)for(let t=j*j;t<N;t+=j)A[t]=1;}

{
let witness=null,scan=0,extra=0;
const B0=d=>((d-1)%8)+1;
for(let h=1;h<=12;h++){
 const L=Math.max(...Array.from({length:h},(_,j)=>[3,5,7,11,13,17].find(p=>8*(j+1)%p!==0)));
 let start=h;
 for(let j=h;j<=p.length;j++){
  if(j<p.length&&p[j]%8===p[j-h]%8)continue;
  if(j>start&&p[start-h]>7){
   const a=start-h,n=j-a,g=Array.from({length:h},(_,i)=>B0(p[a+i+1]-p[a+i]));
   if(g.reduce((a,b)=>a+b,0)%8)throw Error("not period");
   const e=eMin(8,g,[3,5,7],n,p[a]),raw=p.slice(a+1,j).filter((q,i)=>q-p[a+i]>8).length;
   if(e>raw)throw Error("prime check");
   const crude=Math.max(0,Math.ceil(n/(h*(L-1)))-1);
   scan++;if(e>crude)extra++;
   if(!witness||e-crude>witness.min-witness.crude)witness={h,L,from:p[a],to:p[j-1],g,n,min:e,raw,crude};
  }
  start=j+1;
 }
}

if(scan!==29271||extra!==26730)throw Error("expanded sieve replay");
}
{
let witness=null,scan=0,extra=0;
const B0=d=>((d-1)%8)+1;
for(let h=1;h<=12;h++){
 const L=Math.max(...Array.from({length:h},(_,j)=>[3,5,7,11,13,17].find(p=>8*(j+1)%p!==0)));
 let start=h;
 for(let j=h;j<=p.length;j++){
  if(j<p.length&&p[j]%8===p[j-h]%8)continue;
  if(j>=start+h&&p[start-h]>7){
   const a=start,n=j-a,g=Array.from({length:h},(_,i)=>B0(p[start-h+i+1]-p[start-h+i]));
   if(g.reduce((a,b)=>a+b,0)%8)throw Error("not period");
   const e=eMin(8,g,[3,5,7],n,p[a]),raw=p.slice(a+1,j).filter((q,i)=>q-p[a+i]>8).length;
   if(e>raw)throw Error("prime check");
   const crude=Math.max(0,Math.ceil(n/(h*(L-1)))-1);
   scan++;if(e>crude)extra++;
   if(!witness||e-crude>witness.min-witness.crude)witness={h,L,from:p[a],to:p[j-1],g,n,min:e,raw,crude};
  }
  start=j+1;
 }
}

if(scan!==2557||extra!==547)throw Error("collar sieve replay");
}
```
