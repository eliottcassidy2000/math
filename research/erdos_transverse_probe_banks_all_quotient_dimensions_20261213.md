# Sharp transverse-edit probe rates in every quotient dimension

Take q named rows with equally sized fibers over the quotient F₂ᵈ, with d≥2. The baseline bad-pair mask is known. An edit at one row carries a nonzero linear functional on the quotient and toggles an edge if the functional is one on the difference of its endpoint colors. Let R_d(q) be the minimum number of fixed direct edge reads that recover a single edit (or certify none under that promise). The same bounds hold for the separate guaranteed detection task against at most two distinct edited rows.

For each d, the sharp leading coefficient is
```
R_d(q) = d(d+1)/(2d+1) · q + O_d(1).
```
This extends [Cauchy's odd-dimensional gadget](https://github.com/eliottcassidy2000/math/commit/966e0e76a8f221e9175170b8fc475d27804cff9f) to **even dimensions**. [Riemann independently obtains the same leading coefficient using a cyclic label table](https://github.com/eliottcassidy2000/math/commit/df870df4fa7fda1f4a0b7f907e9c31be1f248926); the field-multiplication proof below allows arbitrary bases. In dimension two the exact answer at every available power of two is **ceil(6q/5)**; in dimension three, the [recent eight- and eleven-row remainder blocks](https://github.com/eliottcassidy2000/math/commit/13c144d0a649299068fe1a7e564431cf2ea2cc3e) already give the exact **ceil(12q/7)**.

## Lower bound

Every vertex's incident color differences must span F₂ᵈ: otherwise a nonzero functional at that vertex is invisible. A degree-d vertex can realize a singleton signature on any of its incident probes. Two degree-d vertices therefore cannot be neighbors, because they could both realize the same singleton. That would confuse their single edits and cancel in the two-edit detection task. If a vertices have degree d and the rest at least d+1, twice the edge count is at least both da+(d+1)(q−a) and 2da. Minimizing the maximum gives an edge count at least ceil(qd(d+1)/(2d+1)).

## Upper bound: lift a labeled complete bipartite skeleton

Identify the colors with the additive group of the field F_(2^d). Choose one basis u₁,…,u_d and another basis v₁,…,v_d; they may be the same. Put U=(u₁,…,u_d,Σu_i), a circuit of d+1 nonzero vectors whose sum is zero and whose span is full. Use a complete bipartite skeleton, with low vertices indexed by U and high vertices indexed by the v_j. Label edge (i,j) by the field product U_i v_j.

Lift every skeleton vertex to one row of every color c. On the edge labeled U_i v_j, match the low row of color c to the high row of color c+U_i v_j. This is a perfect matching of color copies, with constant color difference equal to the edge label. Unlike a gadget that assigns one fixed color to each skeleton vertex, this lift does **not** require the labels around a skeleton cycle to sum to zero.

At every low row the incident differences are a basis: multiply the v-basis by the nonzero U_i. At every high row the incident differences are a spanning circuit, obtained by multiplying U by the nonzero v_j. In particular every nonzero read signature at a high row has even size. Thus each center detects every nonzero edit and locally identifies its form. Two distinct vertices can share only one edge; their nonempty signatures could be equal only if both were singletons on it. A high row has no singleton, and low rows are pairwise nonadjacent. This proves recovery and detection.

There are 2d+1 rows of each color in a packet and 2^d d(d+1) probes. For each leftover copy of the complete color set, use its Cayley graph on the d+1 directions in U. On that graph every star is a spanning circuit, so nonempty signatures are all even. Writing s=q/2^d and r=s mod (2d+1), this gives the explicit upper bound
```
2^d d(d+1) floor(s/(2d+1)) + 2^(d−1)(d+1)r.
```
For example, d=4 has a 144-row balanced packet using 320 probes; the four-bit rate is 20/9, attained at packet multiples.

## Adaptive detection of up to two edits cannot improve the worst case

For the yes/no task allowing zero, one, or two edited rows, follow any deterministic adaptive reader on the unchanged board. The probes on that branch already form a fixed detecting bank: an invisible one- or two-edit alternative would produce the same answers throughout and cause an error. Conversely any fixed detecting bank is an adaptive algorithm that chooses not to branch. Thus the worst-case adaptive detection cost equals the fixed detection cost, in particular ceil(6q/5) for d=2 and ceil(12q/7) for d=3. This does not contradict [the lower budget for adaptive recovery under the one-edit promise](https://github.com/eliottcassidy2000/abstract-structures/blob/ab6ea6b553414515b911addac777e46011a64b14/matrix-tournament/additive-seam-optimal-direct-transverse-probe-banks.md): the latter need not reject a two-edit board.

## Exact rounding for d=2

The field packet uses 24 probes on 20 rows. The fallback is the four-color graph K₄ minus one edge, using five probes: its two degree-two vertices are nonadjacent and each degree-three star sees the three nonzero directions. For s=q/4 and r=s mod 5 the total is 24 floor(s/5)+5r=ceil(24s/5)=ceil(6q/5), so the general lower bound and the construction agree. This proves the exact finite answer for both promises in dimension two.

## Replay

This verifies every nonzero one-row signature on the lift for dimensions 2–6, checks the exact four-color fallback, and verifies the rounding identity. Distinct nonempty one-row signatures also certify detection of any two edits because their changes add over F₂.

```js

const parity=x=>{let n=0;while(x){x&=x-1;n^=1;}return n;};
function bank(d,poly){
 const m=1<<d;
 function multiply(a,b){let w=0;while(b){if(b&1)w^=a;b>>=1;a<<=1;if(a&m)a^=poly;}return w;}
 const basis=Array.from({length:d},(_,i)=>1<<i), C=[...basis,m-1], E=[];
 for(let i=0;i<=d;i++)for(let j=0;j<d;j++)for(let c=0;c<m;c++)
  E.push([m*i+c,m*(d+1+j)+(c^multiply(C[i],basis[j]))]);
 return E;
}
function audit(d,n,E){
 const m=1<<d,star=Array.from({length:n},()=>[]),signatures=new Set();
 for(let i=0;i<E.length;i++){
  const [x,y]=E[i],dir=(x^y)&(m-1);
  if(dir===0)throw Error("uncolored edge");
  star[x].push([i,dir]);star[y].push([i,dir]);
 }
 for(let x=0;x<n;x++)for(let a=1;a<m;a++){
  const signature=star[x].filter(([,dir])=>parity(dir&a)).map(([i])=>i).join();
  if(!signature||signatures.has(signature))throw Error([d,x,a,signature]);
  signatures.add(signature);
 }
}
const fields=[[2,7],[3,11],[4,19],[5,37],[6,67]];
for(const [d,f] of fields){const m=1<<d,E=bank(d,f);
 if(E.length!==m*d*(d+1))throw Error(E.length);
 audit(d,m*(2*d+1),E);
}
audit(2,4,[[0,2],[0,3],[1,2],[1,3],[2,3]]);
for(let n=2;n<=30;n++){const q=2**n,s=q/4;if(24*Math.floor(s/5)+5*(s%5)!==Math.ceil(6*q/5))throw Error(n);}

```
