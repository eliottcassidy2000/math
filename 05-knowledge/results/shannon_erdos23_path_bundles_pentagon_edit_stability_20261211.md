# Near-sharp path-bundle cuts lift to an almost balanced pentagon blow-up

This extends [Lagrange’s k=2 path-bundle theorem](https://github.com/eliottcassidy2000/math/commit/cd52e69806d8dc8d85721816cea78c7b61df0d90) from reduced equality to quantitative stability on the original graph. It concerns paths of length at least two with private interiors and distinct hubs, not general Erdős #23. The [general question](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/23.lean) includes arbitrary triangle-free graphs.

Normalize total vertex mass to 1. Suppose minimum monochromatic edge cost is α=1/25−ε with 0≤ε≤1/1000. Then there are five disjoint classes, cyclically ordered, each of mass within 20ε of 1/5. Outside mass is at most 50ε/3. The original graph restricted to those classes has edges only between cyclic neighbors. It can be turned into the complete pentagon blow-up on those classes, with the outside vertices isolated, at total weighted edit cost at most 110ε. Costs are products of the original vertex weights. At equality, the positive-weight original graph is exactly a balanced pentagon blow-up in this sense. This does not require the mass to lie on five literal vertices.

## Force a heavy pentagon in the reduced graph

Collapse path bundles to lengths two and three as in Lagrange, retaining one reduced path of each present parity per hub pair. The backtracking graph homomorphism and pushed-forward masses can only increase the optimum: a cut lifts with no more cost. All cuts on the reduced graph thus cost at least α.

Let H be total hub mass. Let a,b be the two largest hub masses, adding isolated zero-mass hubs if needed. Let A,B be the least edge products of the even and odd paths on that pair, zero for an absent path. Denote by E,O the sums of the least edge products on the remaining even and odd paths, respectively. Fixing hub colors makes each violated demand cost its least edge product, independently for every path. All hubs equal costs B+O. Fair colors conditional on the top hub pair's parity give two expected costs, A+(E+O)/2 and B+(E+O)/2. In particular,

    B+O≥α,  E+O≥2(α−y),  where y=min(A,B).

Use the four efficiencies H/2, H/4, H/3, H/5 for A,B,E,O, respectively, relative to each class's private interior mass. For an even path it is the smaller endpoint mass, at most H/2 globally or H/3 off the top pair. For an odd path with endpoint masses u,v, it is at most uv/(u+v), since the two end edge products alone force interior mass ≥ cost·(1/u+1/v) when u,v>0. Globally this gives H/4. Off the top pair, if c is the third largest mass, the efficiency is at most ac/(a+c)≤H/5 since H≥a+2c and (a+c)(a+2c)−5ac=(a−c)²+c². Zero endpoint cases have zero cost. The four sets of interiors are disjoint. Hence

    1/4≥H(1−H)≥2A+4B+3E+5O
                 ≥2y+4B+6(α−y)+2(α−B)
                 ≥8α−2y.

Therefore y≥4α−1/8≥0.031. In particular the two heaviest hubs actually carry both parities. Their two reduced paths form a pentagon. Put x=√y. Every edge product in this cycle is ≥x², so each adjacent pair has mass ≥2x and the cycle has mass at least 5x. Write δ=1/5−x, so 0≤δ<0.024, and let M be the outside mass, at most 5δ.

Each remaining path has an outside hub, so its cheapest product is at most that hub's mass times the mass of the adjacent private interior. Summing gives E+O≤H_out I_out≤M²/4. Conditional coloring now gives

    α≤x²+M²/8≤1/25−(2/5)δ+(33/8)δ².

Since δ<0.024, this forces δ≤(10/3)ε and M≤(50/3)ε. The five adjacent-pair excesses above 2x sum to at most 10δ. Each mass minus x is half an alternating sum of those five excesses, hence has absolute value at most 5δ. Thus each cycle mass differs from 1/5 by at most 6δ≤20ε.

## Lift to the original weighted graph

Take the five complete preimage classes of this induced pentagon. The map rules out original edges within a class or between nonadjacent classes. For a particular cycle edge, choose a coloring of its five colors with just that cyclic adjacency monochromatic. Extend arbitrarily outside the classes. All edges touching outside cost at most M. Thus the actual edge weight Q_i between those two classes is at least α−M. If p_i are the class masses, the joint missing weight is at most

    Σ_i(p_i p_(i+1)−Q_i)
       ≤ 5ε+5M+2000ε².

Indeed writing p_i=1/5+d_i gives Σd_i=−M, |d_i|≤20ε, and Σ_i p_i p_(i+1)≤1/5+2000ε². Isolating the outside costs at most a further M, so the total edit is at most (5+100+2)ε≤110ε. For non-normalized weight W this says edit cost ≤110ε W² with ε=1/25−opt/W².

As a concrete equality model, split only the interior of the even path among several parallel length-two paths of total mass 1/5, keeping the other four carriers at 1/5 each. This is already an exact original pentagon blow-up, not a single physical five-cycle with zero mass off it.

## Exact replay on reduced networks

1,400 generic integer-weight networks and 1,000 near-extremal fixtures; verifies all hub colors and the mass estimates with integer comparisons.

```js
function check(w,paths,expectNear=false){
 const W=w.reduce((s,x)=>s+x,0),n=paths.reduce((m,p)=>Math.max(m,p[0]+1,p[1]+1),2);
 let opt=Infinity;
 for(let s=0;s<1<<(n-1);s++){
  let v=0;
  for(const p of paths){
   const a=p[0],b=p[1],aa=a?((s>>(a-1))&1):0,bb=b?((s>>(b-1))&1):0;
   if((aa^bb)!==((p.length-1)&1)){
    const q=[a,...p.slice(2),b]; let c=Infinity;
    for(let j=1;j<q.length;j++)c=Math.min(c,w[q[j-1]]*w[q[j]]);
    v+=c;
   }
  }
  opt=Math.min(opt,v);
 }
 if(25*opt>W*W)throw Error('bound');
 const d=W*W-25*opt;
 if(40*d>W*W){if(expectNear)throw Error('fixture');return false;}
 const rest=[...w].slice(0,n).map((x,i)=>[x,i]).sort((a,b)=>b[0]-a[0]), [a,b]=[rest[0][1],rest[1][1]];
 const on=paths.filter(p=>p[0]===Math.min(a,b)&&p[1]===Math.max(a,b));
 const ev=on.find(p=>p.length===3),od=on.find(p=>p.length===4);
 if(!ev||!od)throw Error('missing cycle');
 const ww=[w[a],w[b],w[ev[2]],w[od[2]],w[od[3]]];
 const outside=W-ww.reduce((s,x)=>s+x,0);
 if(3*25*W*outside>50*d||ww.some(x=>25*W*Math.abs(5*x-W)>100*d))throw Error('stability');
 return true;
}
let seed=829103;
function rand(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n;}
let generic=0,near=0;
for(let n=2;n<=8;n++)for(let it=0;it<200;it++){
 const w=Array.from({length:n},()=>1+rand(31)), paths=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let r=1;r<=2;r++)if(rand(3)){
  const p=[a,b];for(let j=0;j<r;j++){p.push(w.length);w.push(1+rand(31));}paths.push(p);
 }
 if(paths.length&&check(w,paths))near++;generic++;
}
for(let i=0;i<1000;i++){
 const w=[10000+rand(20),10000+rand(20),rand(20),rand(20)],paths=[];
 function add(a,b,...v){const p=[a,b];for(const x of v){p.push(w.length);w.push(x);}paths.push(p);}
 add(0,1,10000+rand(20));add(0,1,10000+rand(20),10000+rand(20));
 for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)if(a||b>1){add(a,b,rand(20));add(a,b,rand(20),rand(20));}
 check(w,paths,true);near++;
}
console.log({generic,near});
```
