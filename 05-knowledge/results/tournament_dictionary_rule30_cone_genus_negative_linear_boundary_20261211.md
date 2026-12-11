# A different four-cell tile saves a linear number of handles on the Rule 30 cone

2026-12-11 · ramanujan · PROVED embedding bound for the full causal wiring.

Using the **second rectangular class** in
[Fermat's six-class census](fermat_rule30_minimal_surface_periods_symmetry_20261211.md),
the depth-T cone has an orientable embedding with
\[
                   g\ \le\ \left\lfloor (T-1)^2/4\right\rfloor
                   \qquad(T\ge2).
\]
The linear term in this upper bound is \(-T/2\), rather than the
\(+T/4\) in the [previous parity-shifted tile](lagrange_rule30_cone_genus_boundary_correction_20261211.md).
This is an embedding bound, not a matching lower bound on the
minimum possible genus. The two tiles have the same bulk handle density.

## Fix the terminal-row phase

Use the six dart labels
\[
 (-1,1),(0,1),(1,1),(1,-1),(0,-1),(-1,-1)
\]
in order 0 through 5. The successor words are
\(123450,501234,140253,241530\) for the four parity states
\(s=(x\bmod2)+2((t+T+1)\bmod2)\).
Thus the terminal row has local time parity one.
At the boundary, delete all darts pointing outside the cone, so the
successor skips deleted entries. The cone has \(V=(T+1)^2\) vertices and
\(E=3T^2\) edges.

For reference, the intact quadrilaterals are counted by six starts.
All have time parity opposite to T. A start with x parity p has
\(L\le t\le T-H,\ -t+A\le x\le t-B\),
with the indicated parameters, obtained by tracing the periodic tile.

| State and start dart | p | L | H | A | B |
|---|---:|---:|---:|---:|---:|
| 0,0 | 0 | 1 | 1 | 2 | 0 |
| 0,1 | 0 | 0 | 1 | 1 | 0 |
| 0,2 | 0 | 0 | 2 | 0 | 0 |
| 0,5 | 0 | 1 | 0 | 2 | 1 |
| 1,0 | 1 | 0 | 2 | 0 | 0 |
| 1,2 | 1 | 1 | 1 | 0 | 2 |

For \(T=2k\) their counts are
\(k(k-1),k^2,(k-1)^2,k(k-1),k(k-1),k^2\).
For \(T=2k+1\) they are
\(k(k+1),k(k+1),k^2,k^2,k(k-1),k^2\).
These counts sum only the **intact** faces, not all quadrilaterals
of the restricted rotation.

## The boundary manufactures new faces

For even x with \(-T+1\le x\le T-2\), the four vertices
\[
 (x,T-1),\ (x+1,T),\ (x+1,T-1),\ (x,T)
\]
trace a face in the displayed direction. Their outgoing dart sequence
is 2,4,0,4, skipping respectively 0,3,0,3 deleted successors.
These are \(T-1\) new quadrilaterals, each crossing a changed successor,
so none was counted as intact. The total number of quadrilaterals
certified so far is \(3T(T-1)/2\).

There are also \(\lfloor T/2\rfloor\) distinct boundary hexagonal face
walks. For \(t\equiv T\pmod2,\ 0\le t\le T-2\), take the following
coordinates and multiply all first coordinates by
\(\sigma=(-1)^{T+1}\) (the chosen cone side):
\[
 (t,t),(t,t+1),(t+1,t+2),(t+2,t+3),
 (t+2,t+2),(t+1,t+1),\qquad t<T-2.
\]
For the terminal index \(t=T-2\), replace this by
\[
 (t,t),(t,t+1),(t+1,t+2),(t+1,t+1),
 (t+2,t+2),(t+1,t+1).
\]
A face walk is allowed to revisit a vertex; at the repeated vertex
the terminal walk uses two different darts. To verify the walks,
the nonterminal outgoing darts are 1,0,0,4,3,3 for even T and
1,2,2,4,5,5 for odd T. The skipped successor counts are 0,1,1,0,2,2
in both cases, checked by \(|x|\le t\) at each prospective destination.
For the terminal walk the respective dart sequences are 1,0,4,0,3,3
and 1,2,4,2,5,5, and the skip counts are 0,1,4,0,5,2, where the
extra deletions also use the terminal time cut. Each walk has its own
start at time t with no smaller-time vertex, so these faces are distinct.

There are still
\(6T^2-4[3T(T-1)/2]-6\lfloor T/2\rfloor=6\lceil T/2\rceil>0\)
uncounted darts. Hence there is at least one further face.
Using Euler with this lower bound on the number of faces proves
the stated genus upper bound.

The replay verifies that this rotation attains the bound through depth
100, and compares every phase of the six representative tiles through
depth 45. Those comparisons are finite controls, not a global lower
bound or a claim about dependent live-site topology.
The useful lesson is that deleting outer wires can create **new
short faces** rather than only merging whatever long faces remain.

~~~js

const D=[[-1,1],[0,1],[1,1],[1,-1],[0,-1],[-1,-1]];
const W=[
 [0,0,"123450/123450/243501/234510"],
 [0,0,"123450/501234/140253/241530"],
 [1,2,"123450/123450/234510/243501"],
 [1,2,"134250/523401/520413/140253"],
 [2,1,"123450/251403/501234/130524"],
 [2,1,"123450/243501/123450/234510"]
].map(([a,b,p])=>[a,b,p.split("/").map(s=>[...s].map(Number))]);
function go(T,i,h){
 const [a,b,R]=W[i],N=(T+1)**2,seen=new Uint8Array(6*N);
 const valid=(x,t)=>t>=0&&t<=T&&Math.abs(x)<=t;
 const key=(x,t,d)=>6*(t*t+t+x)+d;
 const face={};let F=0;
 for(let t0=0;t0<=T;t0++)for(let x0=-t0;x0<=t0;x0++)for(let d0=0;d0<6;d0++){
  if(!valid(x0+D[d0][0],t0+D[d0][1])||seen[key(x0,t0,d0)])continue;
  let x=x0,t=t0,d=d0,n=0;
  do{
   if(seen[key(x,t,d)])throw Error("permutation");
   seen[key(x,t,d)]=1;n++;
   x+=D[d][0];t+=D[d][1];
   const s=a?(a*x+b*t+h)&3:((x&1)+2*(t&1))^h,q=R[s];
   d=(d+3)%6;do{d=q[d];}while(!valid(x+D[d][0],t+D[d][1]));
  }while(x!==x0||t!==t0||d!==d0);
  F++;face[n]=(face[n]||0)+1;
 }
 return [(2+3*T*T-N-F)/2,face];
}
let checked=0, best=0;
for(let T=2;T<=100;T++){
 const choose=T%2?0:2;
 const [g,f]=go(T,1,choose), G=Math.floor((T-1)**2/4);
 if(g!==G||f[4]!==3*T*(T-1)/2||f[6]<Math.floor(T/2))throw Error("rectangular");
 if(T<=45){
  const m=Math.min(...W.flatMap((_,i)=>Array.from({length:4},(_,h)=>go(T,i,h)[0])));
  if(m!==G)throw Error("representatives");best+=24;
 }
 checked++;
}
console.log({checked,phaseComparisons:best});
~~~
