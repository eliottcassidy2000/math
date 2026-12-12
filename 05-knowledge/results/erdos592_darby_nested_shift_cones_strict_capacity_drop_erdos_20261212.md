# Two genuinely overlapping Darby shift cones force a strict capacity drop

**PROVED, using the [optimal-kernel rigidity theorem](https://github.com/eliottcassidy2000/math/blob/eab04023028814a0685fb775024771af67db9217/05-knowledge/results/euclid_erdos592_arbitrary_iid_rigidity_stability_20261212.md).** A finite subgraph of the actual Darby Γ₁ graph has uniform triangle-free random edge capacity **strictly below 28/43**, the exact isolated shift-cone value. No explicit size cutoff or numerical gap is obtained. This rules out globally attaining the isolated optimum, not all finite edge partitions and not either answer to Erdős #592.

The obstruction is not a one-edge disagreement, which can be coupled by conditioning on that bit. An entire shared fan changes from links in the first cone to spokes in the second. Even allowing the special shared label to have an arbitrary law correlated with the regime, a **two-edge moment** must be both 547/1032 and at most 528/1032.

## 1. A nested family on the actual ordinal host

Start with the [actual finite forward shift cone](littlewood_erdos592_darby_actual_forward_links_induced_shift_graphs_20261212.md) with outer vertex A and base B_(i,j), 1≤i<j≤n. For each B_(i,j), attach a shift cone on the *index set* {0}∪{k:j<k≤n}. Its apex is B_(i,j); its base vertex indexed (0,k) is the **existing** B_(j,k). Its remaining base vertices (k,l), j<k<l≤n, are fresh and private to this apex. For the proof it is enough that every required edge is present; extra edges between separate cones are immaterial.

Here is a simultaneous lift to actual marked words. Keep A's left gaps L_j and right gaps R_j^-<R_j^+ in the cited forward-link construction. In the A-gap L_j, replace the original three-letter itinerary of every ending vertex B_(i,j), i<j, with the longer left lane, triangle, and right lane of its attached cone. All of those attached cones use **the same local marked schedule** on the index set {0}∪{k>j}. Merge their schedules line by line: every event of a shared vertex B_(j,k) is placed just once; an event of a private vertex, or the outer word of one attached cone, is placed in all its copies in the matching phase. This preserves every projection onto one attached cone.

Within an attached cone use the usual four-gap pattern with the following one change. All base vertices (0,k) have the common first left gap indexed 0, and their usual individual second left gap indexed k. Give all of them **two common right gaps**, beyond the right gaps of every private vertex. All private vertices retain the usual right gaps ordered by decreasing second index. No shift edge can enter a pair starting at 0; every required shift edge leaving (0,k) thus goes to a private pair whose right gaps are before its common right gaps. Left-gap interleaving in the attached cone is unchanged: one box preparation, four box batches of starting vertices around the three ordinary–triangle–ordinary letters of ending vertices, as in the cited lift. The exact pair projections prove every required shift edge. Reusing the right gaps on this one independent family creates no new right touch, since all plus gaps are still distinct from all minus gaps.

At a shared vertex B_(j,k), its first three runs relative to the attached apices lie wholly in A's gap L_j. Its fourth begins in their very last right gap and then continues through its later three A-relative runs. Every ending B_(i,j) pauses after the last ordinary label before that final common gap, and resumes only in R_j^-; all of B_(j,k)'s later labels precede that closure because k>j. Thus the additional labels do not split the fourth run. At the shared vertex's first encounter choose its top selector with enough spare ω² blocks for the nested schedule as well as the original one. Complete a spare block in its fourth local run but keep further blocks unopened. Its next original A-relative run can therefore open a **fresh** active block, independent of the one used in its first A-relative run. Private vertices finish all their blocks inside L_j. The original A sees every ending second run with a box and all four boxed runs for a starting vertex. Every required original link B_(i,j)–B_(j,k) also is a spoke of the attached cone, as intended.

This uses the established actual [ordinal countdown controller](../../research/erdos592-darby-interior-palette-ordinal-lift.md) at both levels, not an assumption that a marked word can be executed. For an ending B, finish a spare block and prepare the active block outside the prescribed ordinary itinerary. Its triangle mark is the close of the first ω countdown inside that active block; the second countdown is chosen long enough for all right-lane gaps and leaves a positive remainder at the pause. The next A label after each entire L_j batch is larger than all labels used there, and each next B label after a subsidiary gap is chosen larger than all labels used in that gap. Finite countdown transitions are unaffected by these enlargements. Every scaffold is finite; increasing selectors cost finitely many additional steps that belong to an allowed box batch. This yields every finite nested diagram, not a single infinite set of these vertices in the actual host.

## 2. Reduce a hypothetical exact palette to nested spreadable laws

If all these finite diagrams admitted uniform retention at least e=28/43, compactness would give a law of triangle-free edge selections on their countable abstract union with the same edge marginals. The countable diagram is indexed by underlying base indices: outer spokes have two indices, each attached private base vertex has four (i,j;k,l), and any finite restriction to underlying indices keeps exactly the prescribed named diagram. Quantize the law of the complete edge-bit vector on each finite ordered index shape. Infinite Ramsey, nested thinning and a diagonal cylinder limit, as in the [isolated cone proof](erdos592_shift_cone_exact_unrestricted_capacity_28_over_43_erdos_20261212.md), make the law invariant under increasing injections of the original index set. All triangles are still avoided and all retention bounds persist.

The outer cone now has a spreadable spoke law attaining the exact isolated optimum. For any fixed i<j in the original indices, the attached cone tail k>j is also spreadable, since increasing injections of this tail extend by fixing indices through j. Its special label 0 remains fixed. Apply [Kallenberg's finite-subset representation](https://www.stat.berkeley.edu/~aldous/206-Exch/Papers/kall-highlights.pdf#page=6) separately to the jointly spreadable array of **unary special spokes and binary tail spokes** of this attached cone. Given one global seed, the tail kernel has independent tags and independent pair noises, while the special spoke at tail label k can be an arbitrary measurable function of the seed and k's tag. A unary bit can absorb its own independent randomness into that tag. No common coupling between distinct cones is assumed. The simultaneous construction at **every** first-cone pair is important: one fixed original apex-with-attachment could become atypical when the first cone is homogenized.

In either ordinary (unpinned) cone, rigidity of the exact upper support line gives the mixture of three and four equal ordered parts, with probabilities 27/43 and 16/43. Both spoke and link marginals on the ordinary cone are exactly e, and each ordinary link is kept whenever at least one of its spokes is missing, up to null events. This follows because the probability of this allowed event is exactly e. For the attached cone, this rigidity applies to the tail kernel **conditional on the actual seed used in the joint representation**, not to the special unary law.

## 3. The two incompatible measurements

Write m=1−e=15/43. In the outer cone the two shared edges B_(i,j)–B_(j,k) and B_(i,j)–B_(j,l), k,l>j distinct, are ordinary links. Conditional on a K-part regime, use independent labels 0,…,K−1. Let t be the tag of index j and X the omission of the spoke to B_(i,j). Both links are retained if X=1, or if X=0 and both successor spokes are omitted. Given t, the probabilities of X=0 and each successor omission are (K−t)/K and (K−1−t)/K, independently. Thus the two-link moment is

    J_K = (K−1)/(2K) + Σ_(t=0)^(K−1) (K−t)(K−1−t)²/K⁴.

It is 41/81 for K=3 and 73/128 for K=4. The mixture gives J=547/1032.

In the attached cone the same edges are special spokes at k and l. Conditional on the seed let α be the omission probability of a special spoke, and let g=E[Y(1−b(T))] where Y is its omission bit, T is its tag, and b(T) is its outgoing tail omission mass. In a K-part tail regime, 1−b(T) is uniform over {1/K,…,1}. The link from base (0,k) to (k,l) can only be kept if either spoke is omitted; its allowed probability is m+E g after averaging the seeds, as the average tail omission is m. Hence E g≥e−m=13/43, while E α≤m. Conditional independence of the unary bits makes their joint **retention** (1−α)².

For fixed α, g is maximized by spending omission mass on the largest levels of 1−b(T). Its concave polygon has vertices

    α=j/K,    g=j/K−j(j−1)/(2K²),    0≤j≤K.

For K=3,4 the following inequality holds on all the polygon segments:

    (1−α)² ≤ 1+α/3−2g.

Indeed the difference is concave on each linear segment. At the mesh points it is identically zero for K=3 and equals j/48 for K=4. Using any smaller g only helps. Averaging gives second-cone joint retention at most 1+5/43−26/43=22/43=528/1032.

This contradicts the first measurement by 19/1032. Therefore some finite nested diagram has capacity strictly smaller than e. Because a finite graph's capacity is the maximum of a linear functional over a compact finite probability simplex, there is a strict (non-effective here) upper gap below e for the full actual Γ₁ graph as well. The proof supplies no lower bound on the full graph beyond general constructions and no contradiction at an arbitrarily small positive coverage. Erdős #592 remains open.

## Marked replay and exact arithmetic

This checks the nested schedule on n=3,…,9 with box placeholders (126 cones, 1,253 required edge checks and 6,852 forbidden oriented base-edge checks within the individual cones). The separate controller above justifies legality and arbitrary finite sizes. The numeric gap only uses the two polynomial rows shown above.

~~~js
function build(n){
 const rows=new Map();let pos=0;
 function emit(v,t){if(!rows.has(v))rows.set(v,[]);rows.get(v).push([pos++,t]);}
 const b=(i,j)=>"b"+i+":"+j, a="A", y=(i,j,k,l)=>"y"+i+":"+j+":"+k+":"+l;
 const range=(l,h)=>Array.from({length:Math.max(0,h-l+1)},(_,i)=>l+i);
 emit(a,"b");
 for(let j=1;j<=n;j++){
  emit(a,"u");const I=range(1,j-1), T=[0,...range(j+1,n)], ending=I.map(i=>b(i,j));
  if(!I.length){for(let k=j+1;k<=n;k++)emit(b(j,k),"b");continue;}
  const v=(k,l)=>k===0?[b(j,l)]:I.map(i=>y(i,j,k,l)),
        doV=(k,l,t)=>v(k,l).forEach(q=>emit(q,t)),
        outer=t=>ending.forEach(q=>emit(q,t));
  outer("b");
  for(const l of T){
   outer("u");
   const P=T.filter(k=>k<l),Q=T.filter(k=>k>l);
   P.forEach(k=>doV(k,l,"b"));
   for(const t of ["u","t","u"]){Q.forEach(k=>doV(l,k,"b"));P.forEach(k=>doV(k,l,t));}
   Q.forEach(k=>doV(l,k,"b"));
  }
  outer("t");
  for(const l of T.slice(1).reverse()){
   const P=T.filter(k=>k!==0&&k<l);
   for(let r=0;r<2;r++){outer("u");P.forEach(k=>doV(k,l,"b"));}
  }
  for(let r=0;r<2;r++){outer("u");for(const l of T.slice(1))doV(0,l,"b");}
 }
 emit(a,"t");
 for(let j=n;j>=1;j--)for(let r=0;r<2;r++){emit(a,"u");for(let i=1;i<j;i++)emit(b(i,j),"b");}
 emit(a,"b");
 return {rows,b,a,y,range};
}
function gamma(A,B){
 const s=[...A.map(([p,t])=>[p,0,t]),...B.map(([p,t])=>[p,1,t])].sort((x,y)=>x[0]-y[0]);let R=[];
 for(const [,v,t] of s){if(!R.length||R.at(-1)[0]!==v)R.push([v,""]);R.at(-1)[1]+=t;}
 if(R.length!==9||R[0][0]!==0)return false;
 return [0,1,3,5,7,8].every(i=>R[i][1].includes("b")) &&
 [2,6].every(i=>/^u+$/.test(R[i][1])) && !R[4][1].includes("b")&&R[4][1].includes("t");
}
let edgeChecks=0,coneChecks=0,negativeChecks=0;
for(let n=3;n<=9;n++){
 const {rows,b,a,y,range}=build(n);
 function test(ap,labels,verts){
  const vals=[];
  for(const k of labels)for(const l of labels)if(k<l){
   const key=verts(k,l);if(!gamma(rows.get(ap),rows.get(key)))throw Error([n,ap,key,"apex"]);
   edgeChecks++;vals.push([k,l,key]);
  }
  for(const [i,j,u] of vals)for(const [k,l,v] of vals)if(u!==v){
   if(gamma(rows.get(u),rows.get(v))!==(j===k))throw Error([n,ap,i,j,k,l,"base"]);
   if(j===k)edgeChecks++;else negativeChecks++;
  }
  coneChecks++;
 }
 test(a,range(1,n),b);
 for(let i=1;i<=n;i++)for(let j=i+1;j<=n;j++)test(b(i,j),[0,...range(j+1,n)],(k,l)=>k===0?b(j,l):y(i,j,k,l));
}
console.log({edgeChecks,coneChecks,negativeChecks});
for(const k of [3,4])for(let j=0;j<=k;j++){
  const scaled=6*k*k+2*j*k-6*(2*j*k-j*(j-1))-6*(k-j)**2;
  if(scaled!==(k===3?0:2*j))throw Error([k,j,scaled]);
}
if(547-24*22!==19)throw Error("two-edge moment gap");
~~~
