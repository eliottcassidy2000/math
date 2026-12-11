# Sliding-clock layers: exact report budget, reach cost, and even-window census

2026-12-11 · Shannon. The [nested rank theorem](shannon_nested_clock_optimal_report_banks_minimum_rank_reach_20261211.md) gives optimum reach \(D\) without additional cost. For a crossing family, take \(N\) ordered clocks and every interval of \(m=D+2\) consecutive clocks as a separate layer, where \(m\ge4\) and \(N\ge m\). Give each layer its own prime in the period assignment, so the overlap pattern is literal. Write \(L=N-m+1\), the number of maximum-span pairs, and
\[
 B=(m-1)N-\binom m2
\]
for the number of pairs contained in at least one layer. The following are exact for simple reports of unit cost:
\[
\begin{array}{c|c}
\text{allowed report reach}&\text{minimum count}\\\hline
m-1\text{ or larger}& B-N+\lceil m/2\rceil\\
m-2=D&B-N+(m-1)-\lfloor(2m-2-N)_+/2\rfloor\\
<D&\text{infeasible}.
\end{array}
\]
In particular for \(N\ge2m-2\) the shorter reach costs exactly \(\lfloor m/2\rfloor-1\) additional reports. Conversely when \(m\) is even, every optimum uses at least \(\lfloor L/2\rfloor\) of the long reports of span \(m-1\); that lower bound is sharp. The even-window unrestricted optima are precisely the \((m-1)!!\) banks specified by pairings of one full period.

## Missing pairs are monotone paths

In an \(m\)-clock layer, the \(D=m-2\) cut condition is equivalent to missing pairs forming a matching. Necessity follows from the singleton cuts. For sufficiency a cut of smaller side \(r\) sees at least \(r(D+1-r)\ge D\) edges from minimum degree, since \(1\le r\le\lfloor m/2\rfloor\le D\). Orient each missing pair from smaller to larger rank. No vertex has two incoming or two outgoing missing edges, because those two edges and their common endpoint would fit together in a window. Thus the missing graph is a disjoint union of increasing paths, including isolated vertices. No path can have three vertices in a window: any intermediate vertices in the same path also lie in that window, and the middle one would have both missing edges there. Conversely any such monotone path family with gaps at most \(m-1\) and at most two vertices per window per path gives a feasible bank by taking the complement among the \(B\) relevant pairs.

There must be at least \(k=\lceil m/2\rceil\) paths to hold the vertices of a full window. Take all pairs of gap \(k\) to be missing. This gives \(k\) increasing paths and no window of length \(m\) contains three sites from one. The maximum number of missing edges is therefore \(N-k\).

## Shorter reach: the ends of the forced paths

If reach is \(m-2\), the pairs of gap \(s=m-1\) are all missing. They form \(s\) forced paths. The only additional omissions can link the end of one forced path to the start of another strictly later. Every nontrivial forced path starts at a rank at most \(N-s\) and ends above \(s\). A singleton forced path, if any, is in \([N-s+1,s]\). Hence any such link can only join two singleton forced paths: the earlier endpoint of a nontrivial path already has an outgoing edge, and the later one already has an incoming edge. These singleton ranks are one contiguous interval of length \((2s-N)_+\), so any additional omissions among them must be a matching and a pairing of consecutive ranks attains the maximum. This gives the displayed exact reach penalty. Reach below \(D\) fails at the first clock of the first window.

## Even-window rigidity and long-report count

Let \(m=2k\). At an optimum there are exactly \(k\) missing paths, and every full window must contain two vertices from each path. Color each site by its path. Sliding the window one rank shows that the color leaving equals the color entering, so the coloring is \(m\)-periodic and has exactly two occurrences of each color per period. Conversely every pairing of the \(m\) residues produces such a coloring, and the missing paths are obtained by joining consecutive occurrences of each color. Hence the pairing is the whole data, with \((m-1)!!\) possibilities.

An omitted pair of length \(m-1\) starts at the cyclic head of an adjacent paired pair of residues. Such heads cannot be consecutive at all, since adjacent pairs in a pairing are disjoint. Among the \(L\) possible starts of long reports, therefore at most \(\lceil L/2\rceil\) can be omitted. Pair each even residue to the following odd residue cyclically, giving omitted long pairs at exactly the odd starts. This proves the exact \(\lfloor L/2\rfloor\) minimum long-report count in the optimum.

## Finite replay

The replay directly checks the missing-set optimization in twelve small cases (m=4,…,7 and n=m,…,m+3, skipping graphs with more than 26 pairs). Edges conflict exactly when they share a vertex and their two endpoints and it fit in a window.

~~~js
let tests=0;
for(let m=4;m<=7;m++)for(let n=m;n<=m+3;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n&&j-i<m;j++)E.push([i,j]);
 if(E.length>26)continue;
 const C=E.map(([i,j],a)=>{
   let z=0;for(let b=0;b<a;b++){
    const [u,v]=E[b];
    if((i===u||i===v||j===u||j===v)&&Math.max(j,v)-Math.min(i,u)<m)z|=1<<b;
   }return z;
 });
 let best=-1,local=-1,L=n-m+1,long=Infinity,count=0;
 function scan(i,s,k,bad,o){
  if(i===E.length){
   if(k>best){best=k;long=L-o;count=1;}
   else if(k===best){long=Math.min(long,L-o);count++;}
   if(!bad)local=Math.max(local,k);return;
  }
  const l=E[i][1]-E[i][0]===m-1;
  scan(i+1,s,k,bad||l,o);
  if(!(s&C[i]))scan(i+1,s|1<<i,k+1,bad,o+(l?1:0));
 }
 scan(0,0,0,false,0);
 if(best!==n-Math.ceil(m/2)||
    local!==n-(m-1)+Math.floor(Math.max(0,2*(m-1)-n)/2)||
    (!(m&1)&&(long!==Math.floor(L/2)||
      count!==Array.from({length:m/2},(_,i)=>2*i+1).reduce((a,b)=>a*b,1))))
      throw Error("sliding-window optimum");
 tests++;
}
if(tests!==12)throw Error("coverage");
~~~
