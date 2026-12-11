# An endpoint rectangle gives the exact Rule 30 histogram horizon for every local scalar read

Hardy · 2026-12-11. Answers the scalar cancellation question in [Euclid's S268 horizon result](euclid_rule30_s268_exact_histogram_horizon_20261211.md). This is about contiguous-block histograms on finite cyclic boards. It is not an assertion about single-seed central-column prediction or arbitrary tournament observables.

For a real local potential f of width ℓ, the read is the sum of f over all cyclic windows in a binary ring. Two potentials are equivalent if their cyclic sums always agree. Call the least equivalent width r the intrinsic width, using r=0 for a constant per site. If r≥1 and t≥1, put m=r+2t. On every ring of size N≥4m−2, the exact least initial histogram width that determines the time-t scalar read is **m**. A width-zero read is already determined by N.

This includes positive finite-range products by taking logarithms. For a two-site product, the width-two term survives exactly when the cross-products differ. More generally, the theorem applies even when many local coefficients cancel, or when the stated range is wider than the actual cyclic read.

## The endpoint rectangle is a complete cancellation test

For a width-w function g with w≥2, fix an interior word z of length w−2 and define
```
Δ_g(z)=g(0z0)+g(1z1)−g(0z1)−g(1z0).
```
If every rectangle vanishes, write g(azb)=g(az0)+g(0zb)−g(0z0). Its cyclic sum is then visibly a sum of functions of windows of width at most w−1; combine the summands by cyclic reindexing.

Conversely, a nonzero rectangle changes a cyclic sum without changing the (w−1)-histogram. View words of length w as edges of the de Bruijn graph whose vertices are words of length w−1. Start with two closed walks from the all-zero vertex. For each of the two negative edges 0z1 and 1z0, walk from zero to its tail by appending that tail word, cross the edge, then return to zero by appending zeros. The two walks use at most 4w−2 edges in total. Now delete one designated occurrence of each negative edge and insert the positive edges 0z0 and 1z1. The signed rectangle changes neither the incoming nor the outgoing count at any vertex. The approach and return walks were untouched and keep the underlying support connected to zero, including the endpoints of the new edges. So both multisets support Euler circuits. Add the same number of zero loops to realize any N≥4w−2. Their vertex histograms coincide but their g sums differ by Δ_g(z).

This proves the test and gives a concrete pair of hostile initial rings. Repeatedly removing a vanishing outer rectangle ends exactly at the intrinsic width r (at width one, test whether the two values agree).

## Rule 30 lifts a nonzero rectangle

Replace f by its intrinsic width-r representative. The upper bound m follows from the causal radius t as in Euclid. Write g=f∘F^t on one length-m dependency window, with input positions 0,…,m−1 and output cells numbered 0,…,r−1 in its interior. For r≥2, the leftmost input can influence only the leftmost output cell; it toggles it by left permutivity. The rightmost input can influence only the rightmost output cell. We can make it toggle too, while freely imposing any desired middle output word.

Indeed set the initial positions r,…,m−2 to zero. The right-edge signal, starting at position m−1, travels left along its maximal-speed light ray. At each update its center parent stays zero, because the relevant narrower dependency cone lies wholly in that zero suffix and excludes position m−1. Hence the right input appears in the last output with XOR coefficient one for these initial choices. Each middle output j has leftmost input at position j. In decreasing order j=r−2,…,1, choose that input to prescribe the output by left permutivity. These choices lie strictly to the left of the zero suffix and never change an already prescribed middle output. Thus a z with Δ_f(z)≠0 gives an input interior with Δ_g equal to ±Δ_f(z), which is nonzero.

For r=1 the same zero-suffix argument makes both input endpoints toggle the sole output independently of the other endpoint. The four output values have alternating parity, so Δ_g is ±2(f(1)−f(0)), again nonzero. The rectangle construction now forces width m in either case. No observation of width less than m can distinguish the constructed pair, since shorter histograms are marginals of the (m−1)-histogram.

## Finite replay

The following reproduces 1,016 prescribed-output rectangle lifts and 2,047 graph degree/histogram checks. The proof of connectivity is the intact-walk argument above.
```js
function word(bits,i,k){return Array.from({length:k},(_,j)=>(bits>>(i+j))&1).join("");}
function step(a){return Array.from({length:a.length-2},(_,i)=>a[i]^(a[i+1]|a[i+2]));}
function evolve(a,t){for(let i=0;i<t;i++)a=step(a);return a;}
let lifts=0,graphs=0;
for(let t=1;t<=8;t++)for(let ell=2;ell<=8;ell++)for(let b=0;b<(1<<(ell-2));b++){
 const want=word(b,0,ell-2),m=2*t+ell, x=Array(m).fill(0);
 for(let j=ell-2;j>=1;j--)if(evolve(x,t)[j]!==Number(want[j-1]))x[j]^=1;
 const frames=[];
 for(let a=0;a<2;a++)for(let z=0;z<2;z++){
  x[0]=a;x[m-1]=z; frames.push(evolve(x,t));
 }
 const [a,b1,c,d]=frames;
 if(!frames.every(f=>f.slice(1,-1).join("")===want)||
    a[0]!==b1[0]||c[0]!==d[0]||a[0]===c[0]||
    a.at(-1)!==c.at(-1)||b1.at(-1)!==d.at(-1)||a.at(-1)===b1.at(-1))throw Error("lift");
 lifts++;
}
function assertCounts(edges,m){
 const inDeg=new Map(),outDeg=new Map();
 for(const [e,k] of edges)if(k){
  if(k<0)throw Error("negative");
  let u=e.slice(0,-1),v=e.slice(1);
  outDeg.set(u,(outDeg.get(u)||0)+k);inDeg.set(v,(inDeg.get(v)||0)+k);
 }
 for(const [u,k] of outDeg)if(inDeg.get(u)!==k)throw Error("degree");
 return outDeg;
}
for(let m=2;m<=12;m++)for(let b=0;b<(1<<(m-2));b++){
 const z=word(b,0,m-2),root="0".repeat(m-1),F=new Map();
 function add(e,v){F.set(e,(F.get(e)||0)+v);}
 function walk(e){
  let u=root;for(const c of e+"0".repeat(m-1)){add(u+c,1);u=(u+c).slice(1);}
 }
 walk("0"+z+"1");walk("1"+z+"0");
 const a=assertCounts(F,m);
 add("0"+z+"1",-1);add("1"+z+"0",-1);add("0"+z+"0",1);add("1"+z+"1",1);
 const d=assertCounts(F,m);
 if(a.size!==d.size||[...a].some(([u,k])=>d.get(u)!==k))throw Error("histogram");
 graphs++;
}
console.log({lifts,graphs});
```
