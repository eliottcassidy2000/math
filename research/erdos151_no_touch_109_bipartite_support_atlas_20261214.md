# Erdős #151: 109 free edges in the degree-nine no-touch case

**Proved with an exact finite replay.** If a graph has order at least 40 and maximum degree nine, with at most 109 edges in no triangle and none of those edges meeting a degree-nine vertex, it has a ten-set containing no ambient maximal clique of size at least two. This extends the [78-edge proof](https://github.com/eliottcassidy2000/math/blob/961a2fca5d161a490af28da454bd0bad2bf3e15b/research/erdos151_no_touch_seventy_eight_weighted_cycle_blockers_20261214.md) and builds on [Euler's improved price for nine simple mates](https://github.com/eliottcassidy2000/each-problem/blob/2b651c564cf4860eadb8d1d3b57e518b8c978407/erdos-151/nine-simple-mates-eighty-two-free-edges.md). The marked and unrestricted cases are separate.

## Lock down the shapes before pricing the blockers

We use the earlier contact ledger and its notation. A support is the pair of parents of a double-free outsider. A support forces a free edge between the associated mates if both parents are usable and at least one is simple. Thus when we restrict to usable parents and delete the possible edge xy between the two nonsimple parents, the remaining support graph is triangle-free. Its support edges are distinct because a repeated support cannot meet a usable parent.

A triangle-free nonbipartite graph on n=7,8,9 vertices has at most 10,13,17 edges, respectively. Its shortest odd cycle, of length 2k+1≥5, has no chord. Each remaining vertex attaches to at most k cycle sites, since those attachments must be independent on the cycle. Mantel bounds the edges away from the cycle. Maximizing (2k+1)+k(n−2k−1)+floor((n−2k−1)^2/4) over the possible k gives the stated values. This lets us use bipartite charts without assuming them: eleven or twelve support edges on seven vertices force K_(3,4) minus at most one edge; fifteen or sixteen on eight force K_(4,4) minus at most one edge or K_(3,5); nineteen or twenty on nine force K_(4,5) minus at most one edge.

Recall that every square of supports gives a safe exchange unless an uncharged exterior free edge blocks the choice of a simple mate of a square vertex. The four representatives plus that mate induce no triangle, have no retained contacts, and have the right cardinality. A representative–representative blocker relates two opposite supports only. For any pair of disjoint supports to be opposite in two different squares, their endpoints must induce K4, so in a bipartite chart such an edge spoils at most one square. A representative–mate blocker on (ab,r) can only appear in a square containing ab and r. The mate parent sees at most one of a,b in a bipartite chart, and its at most four remaining neighbors bound the number of possible fourth vertices. With w=9 its cost is at most one (four choices of mate per square); with w=8 the cost is at most 4/3. With w=7 and xy absent, cost at most 3/2: among four possible squares, at most one contains both x and y, since at least one is already in the support for a square to contain both. That square contributes at most 1/2, and the rest at most 1/3 each.

## How the ledger is covered

* **Nine usable parents.** With w=8 or 9 the entire support graph is triangle-free and F>20 is impossible by Mantel. At the sizes needed on nine vertices, K_(4,5) has 60 squares and loses 12 on deleting one edge. Compare this with the budget 109−h−F at the preceding prices. With w=7, restrict to charged supports, omitting xy if present. The two remaining rows each have exactly 20 charged supports: if b=29, W is the unique ordinary outsider seeing the link edge xy and then xy is absent as a support; if b=30, at least 20 supports charge and at most 20 can, so exactly 20 do. In the first row, there are at least three supports along either nonsimple arm (at least five exterior incidences, one for its nonsimple mate and one for W). For each of their distinct simple endpoints r, W–M_r is forced free: delete the nonsimple parent and r, add W, the arm's outsider, and M_r. Only W–M_r can block that exchange. Deduct these three charges from the blocker budget as W is not used in any square.
* **Eight usable parents.** On the eight usable parents the support graph is triangle-free. Denote the nonusable parent by y. The general cap on its degree in the support graph is six: if it occurs on a support it is marked, so under no-touch has degree at most eight, of which one is toward v and one toward the link. In the w=7,b=29 row it spends one of these contacts on W (hence at most five supports there); the ledger then forces exactly 16 supports on the usable parents and five arms at y. The same one-arm exchange charges five distinct edges W–M_r, separate from the 16 mate-to-mate charges and not blocking any square. In the w=8,b=29 row the prior ordinary-outsider exchange either succeeds or bounds the nonusable support degree by four. In the latter case 21−4=17 supports on eight usable parents violate Mantel. In the remaining rows the possible graphs on eight usable parents have m∈{15,16} supports, and the full graph is exactly the bipartite chart plus F−m arms from y, with at most one nonsimple parent inside the eight. Use all squares, including those through y, in the replay.
* **Seven usable parents.** The b=29 row is ruled out by the independent union of arm lists in the [78-edge proof](https://github.com/eliottcassidy2000/math/blob/961a2fca5d161a490af28da454bd0bad2bf3e15b/research/erdos151_no_touch_seventy_eight_weighted_cycle_blockers_20261214.md). At b=30 the two nonsimple parents have 11 or 12 double-free incidences total, each with five or six. Let d count xy support outsiders, and z count outsiders using either nonsimple parent. There are 23−z charged supports on the seven simple parents. Mantel implies d≤1 (if d=2 then z≤10 and at least 13 on seven), so all supports are distinct. The chart on seven simple parents has m=11 or 12. Add x,y with their prescribed arm sizes and add xy precisely if d=1. Each of x,y has 5−d or 6−d arms.

## Exact replay of the mixed charts

Every eligible square receives a nonnegative integer mass depending only on whether it uses 0, 1, or 2 nonsimple parents; split it evenly over the simple mates. For each possible blocking pair, sum exactly the mass of exchange variants it blocks. The sum of the largest U individual charges bounds the weight spoiled by any U uncharged exterior free edges. It is permitted to choose the mass profile from a finite list depending on the support graph; no knowledge of the actual blockers is used to select it. All weights are integral after dividing among simple mates. The code tests the boundary 109, not just a chosen host. The first portion reproduces the prior ledger using the larger cap, then checks all mixed charts and assigns every ledger row to a covered case. The smallest mixed-chart positive margin in the chosen integer scaling is 16 (eight simple parents, 21 supports, 15 on the usable side).

```js
const rows=[];
for(let u=30;u<=31;u++)for(let e=5;e<=36;e++)
 for(let w=0;w<=9;w++)for(let D=w;D<=11;D++)
  for(let t=0;t<=2+w-D;t++){
   const C=Math.min(e-Math.ceil(w/2),(9-w)*(8-w)/2);
   for(let b=Math.max(w+t,3*u-72+2*e+D-w+t-C);b<=u;b++)
    for(let A=w;A<=Math.min(D,9,b-t);A++){
      const F=b-A-t;
      const lo=2*b-A-t,hi=Math.min(2*b-A+6*t,6*Math.min(D,9),
        72-2*e-D-2*(u-b),D<9?56-D-(u-b):Infinity);
      let loss=(9-w)*(8-w)/2;
      // w=7, b=29, one clean outsider uses both nonsimple parents.
      if(u===30&&e===5&&D===9&&w===7&&b===29&&t===0)loss=0;
      const j=Math.max(0,F-6*(9-A)-loss,b-w-t-6*Math.min(9-w,D-w));
      for(let h=lo;h<=hi;h++)if(h+j<=109)rows.push({u,e,D,w,b,t,h,A,j});
    }
  }
function board(mk,E,limit){
 const edges=[],M=Array.from({length:9},()=>Array(9).fill(-1));
 for(const [a,b] of E){M[a][b]=M[b][a]=edges.length; edges.push([a,b]);}
 let cycles=[];
 for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)for(let c=a+1;c<9;c++)for(let d=a+1;d<9;d++)if(b<d&&b!==c&&c!==d&&M[a][b]>=0&&M[b][c]>=0&&M[c][d]>=0&&M[d][a]>=0){
   let vs=[a,b,c,d], es=[M[a][b],M[b][c],M[c][d],M[d][a]],rs=vs.filter(v=>mk>>v&1);
   cycles.push({n:4-rs.length,es,rs});
 }
 const opts=[[12,12,12],[24,24,12],[12,12,9],[24,24,6]];
 let best=-Infinity, bestOpt;
 for(const weights of opts){
   let bill=new Map, tot=0;
   const add=(k,v)=>bill.set(k,(bill.get(k)||0)+v);
   for(const {n,es,rs} of cycles){
     let w=weights[n]; if(!w)continue;
     tot+=w;
     add(100*Math.min(es[0],es[2])+Math.max(es[0],es[2]),w);
     add(100*Math.min(es[1],es[3])+Math.max(es[1],es[3]),w);
     for(let i=0;i<4;i++)for(let r of rs)if(!edges[es[i]].includes(r))add(3000+es[i]*9+r,w/rs.length);
   }
   let margin=tot-[...bill.values()].sort((x,y)=>y-x).slice(0,limit).reduce((s,v)=>s+v,0);
   if(margin>best){best=margin;bestOpt=weights;}
 }
 if(!Number.isInteger(best))throw Error('noninteger');return [best,bestOpt,cycles.length];
}
function scans(cap){
 const sets=(n)=>Array.from({length:1<<n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>i>>j&1));
 let mins={};
 function accept(key,p,U,typ){
   let val=board(typ===7?127:255,p,U);
   if(!mins[key]||mins[key][0]>val[0])mins[key]=val;
 }
 for(let d=0;d<=1;d++)for(let l=5-d;l<=6-d;l++)for(let k=l;k<=6-d;k++){
 let z=l+k+d;if(z+d<11||z+d>12)continue;
 let m=23-z;if(m>12)continue;
 for(let a=1;a<=3;a++) {
 let b=7-a,cut=a*b-m;if(cut<0||cut>1)continue;
 for(let omit=-1;omit<a*b;omit++){if((omit<0)!==(cut===0))continue;
 let base=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(i*b+j!==omit)base.push([i,a+j]);
 for(const L of sets(7))if(L.length===l)for(const R of sets(7))if(R.length===k){
 let p=[...base,...L.map(i=>[i,7]),...R.map(i=>[i,8])];if(d)p.push([7,8]);
 if(Array.from({length:7},(_,i)=>p.filter(e=>e.includes(i)).length).some(s=>s>5))continue;
 accept([7,d,l,k,m].join("/"),p,cap-53-m,7);
 }
 }
 }
 }

 for(const [w,E,h,maxD] of [[8,21,51,6],[8,22,52,6],[7,21,50,5],[7,22,52,6]])
 for(let m=E-maxD;m<=16;m++)for(let a=1;a<=4;a++) {
 let b=8-a,cut=a*b-m;if(cut<0||cut>1)continue;
 for(let omit=-1;omit<a*b;omit++){if((omit<0)!==(cut===0))continue;
 let base=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(i*b+j!==omit)base.push([i,a+j]);
 for(const L of sets(8))if(L.length===E-m){
 let p=[...base,...L.map(i=>[i,8])];
 for(let ns=w===7?0:8;ns<=(w===7?7:8);ns++){
  const mk=w===7?255^(1<<ns):255;
  if(Array.from({length:8},(_,i)=>i===ns?0:p.filter(e=>e.includes(i)).length).some(s=>s>5))continue;
  let key=[w,E,h,m].join("/");
  let val=board(mk,p,cap-h-m-(w===7&&E===21?5:0));
  if(!mins[key]||mins[key][0]>val[0])mins[key]=val;
 }
 }
 }
 }
 return mins;
}

// Confirm that every surviving ledger row falls in one of the covered regimes.
if(rows.length!==43)throw Error("row count");
for(const {u,e,D,w,b,t,h,A,j} of rows){
 const F=b-A-t;
 if(w===9&&A===9){
   if(F>20)continue;
   if(F<19||109-h-F>=(F===19?48:60))throw Error("nine-mate price");
 }else if(w===8&&A===9){
   if(F>20)continue;
   if(F!==20||4*(109-h-F)>=3*60)throw Error("eight-mate price");
 }else if(w===7&&A===9){
   if(u!==30||e!==5||D!==9||t!==0||j!==20||b<29||b>30)throw Error("seven / nine");
   if(3*(109-h-20-(b===29?3:0))>=2*60)throw Error("seven / nine price");
 }else if(w===7&&A===7){
   if(u!==30||e!==5||D!==9||t!==0||b<29||b>30||h!==(b===29?51:53))throw Error("seven / seven");
 }else if(A===8){
   if(w===7){
     if(u!==30||e!==5||D!==9||t!==0||b<29||b>30||h!==(b===29?50:52))throw Error("seven / eight");
   }else if(w===8){
     if(u!==30||e!==5||F<21||F>22||b<29||b>30||
       (b===29?(h!==50||D!==9||t!==0):(h<(F===21?51:52))))throw Error("eight / eight");
   }else throw Error("eight usable");
 }else throw Error("unexpected");
}
const ans=scans(109);
if(Object.keys(ans).length!==8||Object.values(ans).some(([m])=>m<=0))throw Error(JSON.stringify(ans));

```

## Archive draws

* [Moved-module Newton polygon](https://github.com/eliottcassidy2000/math/blob/6bb70a1493eafae4645e86c311da927ac9db4e17/research/tournament-deck-moved-module-newton-polygon.md): change a weight only after fixing its support chart; keep the minimizing/maximizing geometry distinct from the incidence count.
* [Beatty division of Chung–Graham numerals](https://github.com/eliottcassidy2000/math/blob/6bb70a1493eafae4645e86c311da927ac9db4e17/05-knowledge/results/session125_origin32_numeration_20261031/numeration/BEATTY_BRIDGE.md): the exact remainder/legality mark is needed after coarse compression. Here the deleted bipartite edge is retained alongside the part sizes.
* [Closed knight tours with one anchor](https://github.com/eliottcassidy2000/math/blob/77331417bdb4b7f4876bcd3c7bdab80bd83f3072/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT.md): one obstruction can affect several overlapping traversals, so count against the exact affected exchanges rather than tallying each occurrence independently.

At cap 110 the present small list of weights leaves the eight-simple, 21-support, 15-core chart. A nonpositive union bound is not a counterexample; the top-priced blockers need not coexist or cover disjoint exchange variants.
