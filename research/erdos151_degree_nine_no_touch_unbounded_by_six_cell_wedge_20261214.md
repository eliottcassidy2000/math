# Erdős #151: the degree-nine no-touch case needs no free-edge cap

**Restricted theorem.** Let G have at least 40 vertices and maximum degree nine. Suppose no edge in zero triangles meets a degree-nine vertex. Then G has a ten-set containing no ambient maximal clique of size at least two. There is **no bound on the number of edges in zero triangles**. The case where such an edge meets a degree-nine vertex, and unrestricted #151, remain open.

## A six-cell obstruction in the support matrix

Write S for the nine neighbors of a maximum-degree vertex. A simple mate M_a has just the contact a in S, and that contact is free (lies in no triangle). A double-free outsider D_ab has exactly two contacts a,b in S, both free. Use the [65-edge paper's two-parent exchange](https://github.com/eliottcassidy2000/math/blob/048303f08e35f476c750deaa2ce518b6ace97285/research/erdos151_no_touch_sixty_five_total_free_edges_forced_outside_charges_20261214.md): if both a,b have simple mates, presence of D_ab forces the mate edge M_a–M_b to be free unless the desired ten-set already exists. Such supports cannot repeat.

Assume there is no safe ten-set. The support graph on simple parents cannot contain even a non-induced K_(2,3). Label its parts L of size two and R of size three. For a wedge ab,ac in that complete bipartite grid, use [Gauss's wedge exchange](https://github.com/eliottcassidy2000/math/blob/b2bada44d6100739264b679f444b57b448381f0d/research/erdos151_no_touch_123_open_wedge_exchanges_20261214.md): replace a,b,c by D_ab,D_ac,M_b,M_c. There are no retained contacts. Only D_ab–M_c, D_ac–M_b and M_b–M_c might be present among the newcomers, forming a subgraph of a path. The last edge is not free, because it would lie in the triangle with M_a, joined to both ends by the forced mate edges. Therefore at least one of D_ab–M_c or D_ac–M_b must be free.

Give the cell ab in L×R a right mark if its representative has a free edge to a different right mate in this grid, and a left mark if it has a free edge to a different left mate there. The two marks cannot coexist: the two mates in question are joined by their forced cross edge, which would then be in a triangle. In each of the two rows, at most one cell can lack a right mark, by the row-centered wedge. This requires at least four right-marked cells. In each of the three columns, at least one cell must carry a left mark. That requires at least three further cells in a six-cell grid, a contradiction. This argument uses no total edge count, degree bound on the representatives, or assumed diagonal choice. It works on a K_(2,3) with additional support edges outside it or chords within its parts.

## The census without its cap

Use the no-touch contact inequalities of the [65-edge proof](https://github.com/eliottcassidy2000/math/blob/048303f08e35f476c750deaa2ce518b6ace97285/research/erdos151_no_touch_sixty_five_total_free_edges_forced_outside_charges_20261214.md) and [68-edge refinement](https://github.com/eliottcassidy2000/math/blob/0ebc9cac218553ddb6daa287757b486a2017a07b/research/erdos151_no_touch_sixty_eight_via_mate_graph_four_cycles_20261214.md). Use the same definitions and omit only the test that compares the crossing-edge and mate-edge charges to the total cap. The strict neighbor-degree bound at a deficient parent is a consequence of no-touch, not a budget assumption. The *uncapped* ledger still has 43 rows; all were already present at 109. For these rows the [109-edge structural atlas](https://github.com/eliottcassidy2000/math/blob/00be15a58767e864f19325a73fdbd63c9aa0846f/research/erdos151_no_touch_109_bipartite_support_atlas_20261214.md) determines the bipartite core charts before pricing any exterior blocker. In particular:

- Nine usable parents give the charged K_(4,5) or K_(4,5) minus an edge, with at least seven simple parents; the missing-edge case has all nine simple. The possible uncharged support between the two nonsimple parents is not used.
- Eight usable parents give the same core charts as the 109 atlas, retaining the possible one nonsimple mark. The ordinary-outsider exclusion for eight simple mates and 29 exceptional outsiders uses a direct exchange, not a remaining budget.
- Seven usable parents are all simple. The 29-exception row is impossible by the ordinary-outsider arm test, which uses the existence of an independent union, not any total edge cap. The 30-exception row gives K_(3,4) minus at most one edge on the simple parents.

The replay first enumerates the ledger without any cap check, verifies routing into those regimes, and checks that every retained simple-parent chart contains a pair with at least three common neighbors. It checks that property directly rather than counting wedges or their prices. Thus a safe ten-set exists no matter how many free edges lie outside the neighborhood.

The reusable point is incompatibility of two transverse marks on one matrix cell. The [July signed endpoint census](https://github.com/eliottcassidy2000/math/blob/1f58f54a9db21cc7bfb49d42d2d370bc84c70073/01-canon/theorems/THM-891-invariant-mean-qs-closed-form.md) retains actual coincidences rather than marginal counts; the graph proof likewise needs both loads on the same representative. The [November Stern-prime covering boundary](https://github.com/eliottcassidy2000/math/blob/5e14c36ccf6be70b14dbe70287efe3c987d1d03f/05-knowledge/results/jacobian_eth_prime_wait_20261102/PRIME-MRB.md) is a separate example where extending a fixed obstruction requires a new invariant, not a larger numeric bound. The [March decimal rotation audit](https://github.com/eliottcassidy2000/math/blob/72d8475ec04efb1bc8c24eea7388b2d9835ac3ff/05-knowledge/results/leading_digits_s116h.out) gives the counter-analogy: agreement in a fixed window is not a structural rule. None of these archive transfers is used as a premise.

## Exact structural replay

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
      for(let h=lo;h<=hi;h++)rows.push({u,e,D,w,b,t,h,A,j});
    }
  }

function board(mk,E){
 const N=Array.from({length:9},()=>new Set());
 for(const [a,b] of E)if((mk>>a&1)&&(mk>>b&1)){N[a].add(b);N[b].add(a);}
 for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)
   if([...N[a]].filter(x=>N[b].has(x)).length>=3)return [1];
 return [0];
}
function scans(cap){
 const sets=(n)=>Array.from({length:1<<n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>i>>j&1));
 let mins={};
 function accept(key,p,U,typ){
   let val=board(typ===7?127:255,p,U,typ);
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

if(rows.length!==43)throw Error("ledger");
const K=Array.from({length:20},(_,i)=>[Math.floor(i/5),4+i%5]);
for(const o of rows){
 const {u,e,D,w,b,t,h,A,j}=o,F=b-A-t;
 if(A===9){
  if(w===7){
    if(u!==30||e!==5||D!==9||t!==0||j!==20||b<29||b>30)throw Error("seven / nine");
  }else{
    if(w!==8&&w!==9)throw Error("nine usable number of simple");
    if(F>20)continue; // Mantel.
    if(w===8?F!==20:(F!==19&&F!==20))throw Error("nine-usable shape");
  }
  const f=w===7?20:F;
  for(let mask=0;mask<512;mask++)if(mask.toString(2).replaceAll("0","").length===w)
   for(let i=0;i<(f===19?20:1);i++)
    if(!board(mask,f===19?K.filter((_,j)=>j!==i):K)[0])throw Error("nine-usable grid");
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
const mixed=scans(0);
if(Object.keys(mixed).length!==8||Object.values(mixed).some(([v])=>v!==1))throw Error(JSON.stringify(mixed));
console.log({rows:rows.length,mixed});

```

## Center-local strengthening

It suffices to find a single degree-nine center v such that (i) every edge incident with v is in a triangle and (ii) every free edge from S=N(v) to V−N[v] has both endpoints of degree at most eight. Indeed (i) gives minimum degree one in the link, and (ii) is precisely where the ledger and core reductions use degree at most eight for a free-contact parent or an exceptional outsider. An inside edge of S is never free, since it forms a triangle with v. The wedge contradiction imposes no hypotheses on exterior degrees or exterior free-edge placement. In particular a maximum-degree vertex elsewhere may touch free edges entirely outside N[v]. The degree-nine graph need not satisfy the old global no-touch hypothesis. This still does not allow arbitrary markings on the selected cut.

[Lagrange independently obtained the uncapped global no-touch case](https://github.com/eliottcassidy2000/math/blob/d2bbd1281966d90aa5500741943bee7bbd6497ce/research/erdos151_no_touch_degree_nine_no_budget_20261214.md) by the same six-cell wedge obstruction.
