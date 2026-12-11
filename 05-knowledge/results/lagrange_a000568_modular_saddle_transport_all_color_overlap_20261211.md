# A stationary local transport for every modular color of the tournament saddle

**Proved.** For a finite positive unimodal weight array w, color integer
site i by i mod m. There is a mass-preserving stochastic read with
displacement at most m−1 and with w exactly stationary that maximally
mixes all m colors at once. If W_c is the input mass of color c, the
optimal common mass per color is min_c W_c, attained by the local read.
Among *all* reads reaching that optimum, the least moved unsigned mass
is (m−1) min_c W_c, also attained. This continues
[Riemann's two-site parity transport](https://github.com/eliottcassidy2000/math/commit/4fe37cdf087e7e59d85b9766a3a28c02dac5a59a)
and [Heraclitus's path cut test](heraclitus_signed_adjacent_transport_exact_multipeak_obstruction_20261211.md).

## 1. Optimal interval packing

Use one variable x_s≥0 for each length-m window [s,s+m−1] in the
support. Impose sum_(s: i in window s) x_s≤w_i. The objective is
sum_s x_s. For any weights, its optimum is the minimum weight of a
set of vertices hitting every window. Here is an elementary
shortest-path proof, also giving a construction.

On sites 0,...,n−1, let Z_i=sum_(s≤i) x_s, with Z_i=0 for i<0 and
Z_i flat for i≥n−m. The constraints are Z_i−Z_(i−m)≤w_i and
monotonicity. Add a charged directed edge max(−1,i−m)→i of cost w_i,
zero edges i→i−1, and zero forward edges i−1→i for i>n−m.
The shortest distances from −1 satisfy those constraints and are
maximal coordinatewise, so the final distance is the packing value.
The charged edges on any path to n−1 hit every window: for a start s,
the path crosses its prefix threshold from below s to at least s,
and the charged edge doing so ends at i in [s,s+m−1]. Thus the
shortest distance is at least the weight of a cheapest cover. The
reverse inequality holds since any cover charges each packed window
at least once. Integer capacities give integer packing weights.

For unimodal w the cheapest cover is a residue class. To prove it,
fix a mode and take any cover. List its points in increasing order,
with dummy endpoints −1 and n (zero weight), so consecutive gaps
are at most m. Let j be its first point at or right of the mode
(possibly the right dummy). For each j−am still in range, the a-th
cover predecessor is in range and is at least j−am. Both lie strictly
left of the mode for a≥1. Similarly the a-th successor is no larger
than j+am, both on the decreasing side. Monotonicity allows replacing
these predecessors and successors by the corresponding periodic
points without increasing the total cost. The in-range progression
through j is a full residue class. This proves the optimal value
min_c W_c. If n<m there is no window and an empty color class, so
the result is immediate.

## 2. The stochastic read and the cost of staying local

Within a window s take mass x_s from each of its m input sites and
redistribute that mass uniformly over the same m sites. Unused input
mass stays. Each window contains one of each color: if
u_i=sum_(s: i in window s) x_s, then at output i there is u_i/m
from every color and an additional w_i−u_i from its own color.
This makes w stationary and gives common mass sum_i u_i/m=sum_s x_s.
No channel can have a larger common mass per color than the smallest
input total. Moreover at most one of the m common color contributions
at any output can come from a stationary input at that site. Thus
achieving common mass M forces at least (m−1)M moved mass. This read
moves exactly that much.

Two variants are useful. Send each window's used mass to its left
endpoint for a one-sided read; for *arbitrary* w this maximizes
common mass among all reads with shifts 0,−1,...,−(m−1). In fact the
m sources at any output have distinct colors, so their common output
amounts are exactly feasible window weights. The same hitting-set
formula therefore applies without unimodality in the one-sided case.
Or send each window to a middle site, reducing maximum displacement
to floor(m/2) without stationarity, still moving the same amount.
That radius is sharp in the worst case: if 2r+1<m then no output
can see every color. With stationarity the worst-case radius m−1
is also sharp: on one uniform length-m block, full mixing requires
every output to receive positive mass from every input.

## 3. Fourier interpretation and the actual tournament saddle

For a nontrivial m-th root of unity omega the transported signed
(or complex) envelope is exactly omega^i(w_i−u_i) at output i.
Its L1 mass is W−m min_c W_c, with W=sum_i w_i, simultaneously
for every nontrivial character. This is a joint mixing optimum,
not a claim that every individual complex character attains its
own scalar lower bound for m>2.

In the [folded tournament trace calculation](https://github.com/eliottcassidy2000/math/commit/f2c56242dd06f509d41f8bc1a99891ad51f61985),
only m=2 is needed for the actual identity parity. For that
unimodal envelope and any fixed m the residue residual is at most
sum_(a=1)^(m−1)|hat w(2 pi a/m)|, by finite Fourier inversion on
the residue classes. Using the known fourth-difference bound, each
nonzero-frequency summand is O_m(sigma^−4). Thus even a finite bank
of fixed modular contaminants of size O(n²) could be removed
simultaneously with m chosen as their common period. The positive
binomial signal remains asymptotically unchanged since the transport
is stationary on the saddle envelope w, for which
||Bin(b,p)−w||_1=o(1), and stochastic maps contract L1. No additional
modular components are asserted to occur in the existing trace.

## Exact replay

Construct integer window packings by shortest paths on 30,651
unimodal array/period settings. Verify every capacity, color total,
stationarity identity and optimal overlap by exact integer arithmetic.

```js
const sum=x=>x.reduce((a,b)=>a+b,0);
function pack(w,m){
 const n=w.length;
 if(m>n)return [];
 // Vertex i+1 means prefix position i; vertex zero is the left boundary.
 const E=[];
 for(let i=0;i<n;i++){
  E.push([Math.max(0,i-m+1),i+1,w[i]],[i+1,i,0]);
  if(i>n-m)E.push([i,i+1,0]);
 }
 const d=Array(n+1).fill(Infinity);d[0]=0;
 for(let j=0;j<n+1;j++){
  let change=0;for(const [i,k,c] of E)if(d[i]+c<d[k]){d[k]=d[i]+c;change++}
  if(!change)break;
 }
 return Array.from({length:n-m+1},(_,i)=>d[i+1]-d[i]);
}
function check(w,m){
 const n=w.length,x=pack(w,m),W=Array(m).fill(0),used=Array(n).fill(0);
 for(let j=0;j<n;j++)W[j%m]+=w[j];
 for(let k=0;k<x.length;k++){
  if(x[k]<0||x[k]%1)throw Error("negative flow");
  for(let i=k;i<k+m;i++)used[i]+=x[k];
 }
 if(used.some((u,i)=>u>w[i])||sum(x)!==Math.min(...W))throw Error(["pack",w,m,x]);
 // Numerator of the colored output; divide by m.
 const read=used.map((u,i)=>Array.from({length:m},(_,r)=>u+(r===i%m?m*(w[i]-u):0)));
 if(read.some((v,i)=>sum(v)!==m*w[i]))throw Error("stationarity");
 if(sum(read.map(v=>Math.min(...v)))!==m*sum(x))throw Error("overlap");
 for(let r=0;r<m;r++)if(sum(read.map(v=>v[r]))!==m*W[r])throw Error("mass");
 return 1
}
let checks=0;
for(let n=1;n<=8;n++)for(let a=0;a<4**n;a++){
 const w=Array.from({length:n},(_,i)=>1+(a>>(2*i)&3));
 let dec=false,ok=true;for(let i=1;i<n;i++){if(w[i]<w[i-1])dec=true;if(dec&&w[i]>w[i-1])ok=false}
 if(ok)for(let m=2;m<=n+1;m++)checks+=check(w,m);
}
console.log({checks});
```
