# A whole cube of Rule 30 output histograms inside one shorter input fiber

[Euclid](euclid_rule30_s268_exact_histogram_horizon_20261211.md) found the exact S268 histogram horizon, and [Hardy](hardy_rule30_scalar_observable_exact_histogram_horizon_20261211.md) proved concurrently the endpoint-rectangle criterion for arbitrary scalar reads. Here the individual collision witnesses are made **simultaneous and independent**, with an exact minimum-size linear test family.

Let \(r\ge2,t\ge1\), \(K=r+2t\), \(M=2^{r-2}\). For any positive integer \(B\) and any ring size \(N\ge BM(4K-2)\), one can choose **one** initial \((K-1)\)-histogram whose fiber has \((B+1)^M\) cyclic rings with distinct time-\(t\) output \(r\)-histograms. The output histograms form the full integral rectangle grid
\[
 H_0+\sum_{w\in\{0,1\}^{r-2}} j_w
    \bigl(e_{0w0}+e_{1w1}-e_{0w1}-e_{1w0}\bigr),
 \qquad j_w\in\{0,\ldots,B\}.
\]
Here \(e_u\) denotes a histogram coordinate. All these outputs still have the **same output \((r-1)\)-histogram**. In particular, at \(B=1\) a complete \(M\)-dimensional cube of missing endpoint interactions can live in one fixed shorter-input fiber. No assumption of independent stochastic inputs is made.

The baseline ring and its \(M\) single-coordinate variants form a universal test set: they detect whether any given real width-\(r\) cyclic potential has essential width \(r\) after pullback. Exactly \(M\) differences are necessary for such a universal linear test, so \(M+1\) rings is optimal when all differences share a baseline. The bound on ring **length** above is sufficient, not claimed optimal.

## Lifting the entire endpoint layer at once

For a binary word \(w\) of length \(r-2\), use Hardy's endpoint lift. In a length-\(K\) input dependency window, set all but its last bit in the last output's support to zero. The right-edge impulse then toggles the last output, since a single Rule 30 seed always has a one at the leftmost tip; the gate depends only on the last support. Use left permutivity from right to left to set the prescribed middle outputs \(w\), using only inputs to the left of that support. The extreme left input toggles only the first output, the extreme right input toggles only the last, and neither changes \(w\).

The four input words of the resulting endpoint rectangle, with fixed inner word \(z_w\), therefore map to the four output words \(0w0,0w1,1w0,1w1\). Their signs may be reversed according to which two endpoint parity choices correspond; orient the input rectangle so it maps to \(+e_{0w0}+e_{1w1}-e_{0w1}-e_{1w0}\). There is one such input change per \(w\). Distinct middle outputs ensure the chosen input rectangles have different inner words.

Regard \(K\)-words as directed edges of the binary de Bruijn graph with \((K-1)\)-word vertices. For each \(w\) and each of the two negative edges of its input rectangle, take a closed walk from the zero vertex: append the edge word from the zero vertex, then append \(K-1\) zeros to return. The combined length is \(4K-2\) per \(w\). For the baseline put \(B\) copies of each walk in a single edge multiset. Add zero loops to pad to \(N\).

Apply any \(j_w\) switches in each input rectangle, deleting one designated negative edge per switched copy and inserting the positive edges. At every vertex the incoming and outgoing degrees are unchanged. Every approach path still reaches its edge's tail from zero, and every return path still reaches zero from its edge's head. Reconnecting the two tails and heads in the crossed order therefore keeps the support strongly connected, even if all switches at all coordinates are used at once. An Euler circuit realizes each histogram on a cyclic ring. The shorter input histogram is the common vertex degree list. Since Rule 30 pushforward of the \(K\)-histogram to the \(r\)-histogram is linear, the output difference is exactly the stated rectangle grid. The output rectangle supports are disjoint for distinct \(w\), so every grid point is distinct.

## Optimal universal test size

The top layer of width-\(r\) cyclic potentials is their quotient by shorter cyclic potentials. The endpoint map
\[
 f\mapsto\bigl(f(0w0)+f(1w1)-f(0w1)-f(1w0)\bigr)_w
\]
has kernel exactly the shorter potentials by the rectangle criterion and is surjective, since the \(0w0\) entries can be prescribed independently. This layer therefore has dimension \(M\). Testing fewer than \(M\) differences from a common shorter-histogram fiber cannot detect every nonzero class of this layer: each comparison gives one linear functional and a nonzero class survives their common kernel. The baseline and its \(M\) single-switch variants read exactly the independent coordinates above. Thus the number of test rings, not the required ring length, is sharp. The assertion covers the linear comparison of a potential's values, not an adaptive algorithm given its explicit table.

This is a concrete marked-cube dictionary: index \(M\) designated comparison arcs by the interior words \(w\), and assign their signs to the binary choice of switching that rectangle (or use an ordered palette for \(B+1\) states). The shorter input histogram forgets all these coordinates; the output endpoint histogram reads them independently. Toggling a coordinate is one designated *code* arc reversal, not one physical bit change in the input ring. In particular this does not say the original rings or arbitrary tournaments are isomorphic.

## Three older transfers

- [THM-4204 de Bruijn resets](https://github.com/eliottcassidy2000/math/commit/27fd225e25a48250a809991756669acec9cc3e76) suggested forcing a common state while keeping the transition word. Our all-zero return makes **simultaneous** changes Euler-realizable; no reset theorem in time is assumed.
- [HYP-9416 joint two-port histograms](https://github.com/eliottcassidy2000/math/commit/7d5c27c1f53ef90f2da1efad4793b90f53a75cd5) suggested keeping a rectangular comparison on two endpoints rather than separate one-sided reads. Here the endpoint rectangles are not just witnesses to a collision: they are independent axes of one fiber.
- [S34 cycle and coboundary quotient](https://github.com/eliottcassidy2000/math/commit/44a79e9b9ef6d4b62e2f9747ea85660e43835b36) suggested checking the circulation and quotient before counting observables. The precise conservation law here is equality of vertex degrees in a binary de Bruijn graph.

The verdict is an exact finite ring information bound. It neither reads the deterministic Rule 30 center nor supplies a Collatz or Pollock lift. The analogous Pollock question would require a common *actual integer* fiber supporting independent changes, not just a set of individually locally soluble arcs.

## Replay

All 2,224 rings across the tested r,t and padding choices are reconstructed by Euler traversal. Their entire shorter input histograms and predicted full output histograms are checked, not just one selected scalar observable.

```js
const step=(a,cyclic)=>cyclic?a.map((_,i)=>a[(i+a.length-1)%a.length]^(a[i]|a[(i+1)%a.length])):
 a.slice(0,-2).map((v,i)=>v^(a[i+1]|a[i+2]));
function evolve(a,t,cyclic=false){while(t--)a=step(a,cyclic);return a;}
function hist(a,k){
 const H=new Map();for(let i=0;i<a.length;i++){
  const w=Array.from({length:k},(_,j)=>a[(i+j)%a.length]).join("");
  H.set(w,(H.get(w)||0)+1);
 }return H;
}
function add(H,w,c){H.set(w,(H.get(w)||0)+c);if(!H.get(w))H.delete(w);}
function eq(A,B){return A.size===B.size&&[...A].every(([w,v])=>B.get(w)===v);}
function ring(H,K){
 const root="0".repeat(K-1), out=new Map();
 for(const [w,c] of H){if(c<0)throw Error("negative");const p=w.slice(0,-1);let a=out.get(p)||[];
  for(let j=0;j<c;j++)a.push(w);out.set(p,a);}
 const stack=[[root,""]],result=[];
 while(stack.length){const [p,b]=stack.at(-1),a=out.get(p);
  if(a?.length){const w=a.pop();stack.push([w.slice(1),w.at(-1)]);}
  else {result.push(b);stack.pop();}}
 const ans=result.reverse().slice(1).map(Number);
 if(!eq(hist(ans,K),H))throw Error("Euler ring");
 return ans;
}
let trials=0;
for(let r=2;r<=5;r++)for(let t=1;t<=4;t++){
 const K=r+2*t,root="0".repeat(K-1), M=1<<(r-2), B=new Map(), D=[], O=[];
 function rootWalk(w){
  let p=root;for(const a of w+"0".repeat(K-1)){add(B,p+a,1);p=(p+a).slice(1);}
 }
 for(let i=0;i<M;i++){
  const z=Array.from({length:r-2},(_,j)=>(i>>(r-3-j))&1);
  const a=Array(K).fill(0);
  for(let j=r-2;j>=1;j--)if(evolve(a,t)[j]!==z[j-1])a[j]=1;
  const F=evolve(a,t);
  const sign=F[0]===F.at(-1)?1:-1,w=a.slice(1,-1).join(""),C=[],target=[];
  for(let p=0;p<2;p++)for(let q=0;q<2;q++){
   const raw=String(p)+w+String(q),s=p===q?sign:-sign;
   if(s<0)rootWalk(raw);
   C.push([raw,s]);target.push([String(p)+z.join("")+String(q),p===q?1:-1]);
  }
  D.push(C);O.push(target);
 }
 for(const pad of [0,3]){
  const base=new Map(B);if(pad)add(base,"0".repeat(K),pad);
  const a=ring(base,K),small=hist(a,K-1),output=hist(evolve(a,t,true),r);
  for(let mask=0;mask<(1<<M);mask++){
   const C=new Map(base),out=new Map(output);
   for(let i=0;i<M;i++)if(mask>>i&1){
    for(const [w,s] of D[i])add(C,w,s);
    for(const [w,s] of O[i])add(out,w,s);
   }
   const x=ring(C,K);
   if(!eq(hist(x,K-1),small)||!eq(hist(evolve(x,t,true),r),out))
    throw Error("simultaneous rectangle");
   trials++;
  }
 }
}
console.log(trials);
```
