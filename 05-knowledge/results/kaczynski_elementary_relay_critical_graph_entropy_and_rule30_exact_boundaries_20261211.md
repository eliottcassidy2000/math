# Critical relay layouts: seven graphs, four entropies, and exact Rule 30 boundaries

Extend [Shannon's mean-cost census](shannon_elementary_automata_no_vertical_mixed_relay_periods_20261211.md). The local model remains no vertical wires, adjacent-pair partitions at the junctions. Count partitions, not cosmetic permutations of their alphabet labels.

**Proved and finite-exact.** Across all 256 elementary rules the graph of transitions on optimal cycles has exactly seven isomorphism types. Its near-optimal layout entropy (bits per junction) takes four values:

| critical graph | rules | entropy |
|---|---:|---:|
| one loop | 32 | 0 |
| two disconnected loops | 20 | 0 |
| directed 2-cycle | 170 | 0 |
| directed 3-cycle | 8 | 0 |
| a loop on one vertex of a directed 2-cycle | 8 | log₂ φ |
| two directed 2-cycles sharing a center | 16 | 1/2 |
| four vertices with two outgoing edges each | 2 | 1 |

Here φ=(1+√5)/2; the last two rules are 51 and 204. Rule 30's only critical cycle alternates parity 0110 and the full pair 0123. So an asymptotically optimal placement must alternate except across o(n) exceptional junction transitions. This is stronger than identifying one optimal periodic layout and is not a lower bound for arbitrary planar simulation.

For a *finite* unanchored Rule 30 row with n junction encoders (n−1 decoders between them), the minimum product of alphabet sizes and its number of minimizing partition words are:

    n=1:  1, 1
    n=2:  4, 2
    even n≥4: 2^(3n/2−1), 2
    odd n≥3:  12·8^((n−3)/2), 2(n−1).

The boundary effect is real: these finite minimizers need not be a pure alternating phase, and the odd-size tie count grows linearly even though the bulk entropy is zero.

## Critical edges and entropy

In the 15-partition compatibility digraph each edge into Q has cost log₂|Q|. Let μ be minimum cycle mean. An edge is critical iff it belongs to a zero-excess simple cycle (after subtracting μ from each edge cost). Equivalently, it belongs to a zero-excess closed walk of length ≤15: any zero walk is a union of nonnegative-excess simple cycles, and any positive summand would violate equality. Therefore minimum products along return paths of length at most 14 suffice to test every edge exactly. The replay below compares products under integer power, with no floating logarithms.

On a length-n path strip off simple cycles until an acyclic tail of length ≤14 remains. Every simple cycle with a noncritical edge pays at least Δ>0 in excess (minimum over finitely many positive cycles); each such cycle accounts for at most 15 noncritical edges. The residual excess error is bounded. Thus any path of excess o(n) has o(n) noncritical edges. Conversely, every critical edge is tight for a common potential: use shortest paths from an extra zero-cost source after subtracting μ (no negative cycles); summing the nonnegative reduced costs on each critical cycle forces equality termwise. Hence critical runs have bounded excess by telescoping, and even o(n) noncritical edges suffice for asymptotic optimality.

For precise counting take any excess allowance s_n→∞ with s_n=o(n). Pure critical paths give exponential rate equal to the logarithm of their largest adjacency spectral radius ρ. For the upper bound choose the o(n) exceptional positions and split into critical runs. At fixed ε>0 the count of a critical run of length l is bounded by C_ε(ρ+ε)^l by finite-dimensional matrix powers, while the exceptional positions and endpoint choices cost exp(o(n)). Let ε→0. Thus the displayed entropy describes all near-optimal words (not just cycles). The two-cycle-with-loop has spectral radius φ by its quadratic characteristic polynomial, the pair of 2-cycles has √2, and the last graph's constant outgoing degree gives 2.

## Exact finite boundary replay

The recurrence retains the minimum terminating product and its multiplicity at each last partition. The cost vector at length six is eight times the vector at four, and at seven eight times the vector at five; homogeneity makes this true forever. Therefore the minimizer transition masks are two-periodic, and multiplicity propagation takes the same linear map every two lengths on each parity. The second finite difference of the vectors of counts vanishes on (4,6,8) and (5,7,9); applying the same map proves affine count vectors from then on. The minimum endpoint totals at the displayed start lengths give the formulas.

~~~js
const P=[];function gen(a){if(a.length===4){P.push([a,Math.max(...a)+1]);return;}for(let z=0;z<=1+Math.max(-1,...a);z++)gen([...a,z]);}gen([]);
const G=f=>P.map(([u])=>P.map(([v])=>{const d=new Map();for(let x=0;x<8;x++){const a=x>>2,b=x>>1&1,c=x&1,w=4*u[2*a+b]+v[2*b+c],z=f>>x&1;if(d.has(w)&&d.get(w)!==z)return false;d.set(w,z);}return true;}));
function inspect(f){
const ok=G(f),S=15;
const dp=Array.from({length:S},(_,o)=>{let cur=Array(S).fill(null);cur[o]=1n;const all=[cur];for(let j=1;j<=S;j++){const nxt=Array(S).fill(null);for(let i=0;i<S;i++)if(cur[i]!==null)for(let k=0;k<S;k++)if(ok[i][k]){const z=cur[i]*BigInt(P[k][1]);if(nxt[k]===null||z<nxt[k])nxt[k]=z;}cur=nxt;all.push(cur);}return all;});
let b=null,d=0;for(let o=0;o<S;o++)for(let j=1;j<=S;j++){let a=dp[o][j][o];if(a!==null&&(b===null||a**BigInt(d)<b**BigInt(j))){b=a;d=j;}}
const crit=ok.map((row,i)=>row.map((edge,j)=>edge&&Array.from({length:S},(_,k)=>k).some(k=>{let x=dp[j][k][i];return x!==null&&(x*BigInt(P[j][1]))**BigInt(d)===b**BigInt(k+1);})));
const info=[];const reach=crit.map((r,i)=>r.map((x,j)=>i===j||x));for(let k=0;k<S;k++)for(let i=0;i<S;i++)for(let j=0;j<S;j++)reach[i][j]||=(reach[i][k]&&reach[k][j]);
const gone=new Set();for(let i=0;i<S;i++)if(!gone.has(i)&&crit[i].some(x=>x)){const vs=reach[i].flatMap((x,j)=>x&&reach[j][i]?[j]:[]);for(const v of vs)gone.add(v);const edges=vs.reduce((t,k)=>t+vs.filter(l=>crit[k][l]).length,0);info.push([vs.length,edges]);}
const edges=crit.flatMap((r,i)=>r.flatMap((x,j)=>x?[[P[i][0].join(""),P[j][0].join("")]]:[]));
return {b,d,info,edges,ok,P};
}
const bins={};
for(let f=0;f<256;f++){
  const E=inspect(f).edges, V=[...new Set(E.flat())].sort();
  const e=new Set(E.map(x=>x.join(","))); let canonical="";
  function perm(a,t){
    if(!a.length){const w=t.flatMap(x=>t.map(y=>Number(e.has(x+","+y)))).join("");
      if(!canonical||w<canonical)canonical=w;return;}
    for(const x of a)perm(a.filter(y=>y!==x),[...t,x]);
  }
  perm(V,[]);const k=V.length+":"+canonical;bins[k]=(bins[k]??0)+1;
}
const expect={"1:1":32,"2:0111":8,"2:1001":20,"3:001001110":16,
  "2:0110":170,"3:001100010":8,"4:0011110000111100":2};
if(Object.keys(bins).length!==7||Object.entries(expect).some(([k,v])=>bins[k]!==v))
  throw Error("critical graph census");
const z=inspect(30);
if(JSON.stringify(z.edges)!=='[["0110","0123"],["0123","0110"]]')throw Error("Rule 30 critical");
let F=[null,z.P.map(p=>[BigInt(p[1]),1n])];
function add(v,j){
  let best=null,ct=0n;
  for(let i=0;i<15;i++)if(z.ok[i][j]&&v[i]){
    const b=v[i][0]*BigInt(z.P[j][1]);
    if(best===null||b<best){best=b;ct=v[i][1];}
    else if(b===best) ct+=v[i][1];
  }
  return best===null?null:[best,ct];
}
for(let n=2;n<=9;n++)F[n]=z.P.map((_,j)=>add(F[n-1],j));
for(let i=0;i<15;i++){
  const [a,b,c]=[4,6,8].map(n=>F[n][i]);
  if(Boolean(a)!==Boolean(b)||Boolean(b)!==Boolean(c)||
     (a&&(b[0]!==8n*a[0]||c[1]-b[1]!==b[1]-a[1])))throw Error("even recurrence");
  const [u,v,w]=[5,7,9].map(n=>F[n][i]);
  if(Boolean(u)!==Boolean(v)||Boolean(v)!==Boolean(w)||
     (u&&(v[0]!==8n*u[0]||w[1]-v[1]!==v[1]-u[1])))throw Error("odd recurrence");
}
function minimum(A){
  let b=null,ct=0n;
  for(const r of A)if(r){if(b===null||r[0]<b){b=r[0];ct=r[1];}
    else if(r[0]===b)ct+=r[1];}
  return [String(b),String(ct)].join(",");
}
if([1,2,3,4,5,6,7].map(n=>minimum(F[n])).join(";")!=="1,1;4,2;12,4;32,2;96,8;256,2;768,12")
  throw Error("boundary census");
~~~

## Archive draws

* [THM-266 endpoint transfer boundary](../../01-canon/theorems/THM-266-endpoint-transfer-boundary.md): carry the last partition with its exact count; unlike the bulk mean, it resolves odd-length ties.
* [THM-4486 min–max cycle density](../../01-canon/theorems/THM-4486-min-max-cycle-density-game.md): normalize by a cycle rate and use a common potential, so one can price every excursion off the optimal graph.
* [Chan–Pak reservoir-slide entropy](chanpak_reservoir_slide_20261115/SLIDE_ENTROPY.md): separate value from the number of physical addresses attaining it; the critical spectral radius prices the latter.
