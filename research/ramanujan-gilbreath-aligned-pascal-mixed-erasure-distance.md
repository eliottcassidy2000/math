# An exact mixed-fault distance for aligned Pascal reads

**Proved for the binary pending-output model.** The [aligned inverse-Pascal rank formula](https://github.com/eliottcassidy2000/math/blob/cd20ba0ba1c8126e573d8218f63f5f401d1d7648/research/gilbreath-inverse-pascal-aligned-window-cut-rank.md) counts independent pending directions, but its row operations need not preserve a physical error budget. The exact distance is a weighted minimum of distances of the high-address component codes. Whole-block erasures and single-cell erasures have different prices.

Let the observed indices be a·2^b+t with high addresses a in a fixed finite set A and every low address 0≤t<2^b. For each low address s, let C_s be the binary code on A spanned by the vectors ([h is a submask of a])_(a∈A) for past free addresses h·2^b+s. Put d_s=d_min(C_s), with d_s=∞ for C_s={0}. The object to reconstruct is the pending output before erasures, equivalently the list of coefficient vectors v_s∈C_s, not unobservable differences between histories. Fixed past bits only translate the code.

After up to g entire high blocks are lost, the worst-case remaining distance (including a collapsed nonzero direction as distance zero) is
```
D_g = min_s  2^(b − popcount(s)) · max(d_s − g, 0).
```
With at most e false cell values and q additional erased cells, guaranteed reconstruction is therefore equivalent to **2e+q<D_g**. Statements about a nonzero code assume there is some pending direction; for the zero code reconstruction is automatic.

## Proof

By Lucas, the actual output array is the vector-valued Boolean polynomial f(t)=Σ_s v_s t^s. The superscript s denotes a squarefree monomial, not an integer power. Each coefficient independently ranges over C_s. We weigh the original array of individual cells, not its transformed coefficients.

Split on one low bit, writing f=f₀+x f₁. Its two physical halves are (f₀, f₀+f₁). If f₁=0 and f₀≠0, the weight is 2 wt(f₀). Otherwise the two weights add to at least wt(f₁), since any position with f₁=1 is occupied in exactly one half. Induction proves the lower bound min_s 2^(b−popcount(s))d_s. A minimum word v_s at one low monomial attains it. No nesting or special structure of the C_s is required.

For a fixed deletion set of high blocks, puncture each C_s there and use the same argument. If some nonzero v_s is killed outright, the original output has an invisible nonzero direction. Otherwise distances are those of the punctured codes. A chosen vector of original weight w loses at most g nonzero high coordinates and its weight can be reduced to max(w−g,0) by choosing the deletions on its support. Minimize over s and then over the vector; this yields D_g. Finally, a difference of weight D_g can be made ambiguous by erasing up to q differing cells and splitting the remaining disagreement between two reports with at most e lies each. This proves sharpness, not just a decoding guarantee.

For example, with b=2, A={8,…,15}, and past free addresses 12 and 7, the two relevant low labels are 0 and 3. They have high distances 2 and 4, respectively. Thus D₀=4 and D₁=3: one entire block loss still allows either one erroneous cell or two extra erasures, but not both. D₂=0 even though the second direction alone would still be visible. The most vulnerable direction therefore changes with the kind of loss.

If a whole-block erasure costs λ and a cell erasure costs μ, the cheapest way to lose injectivity is exactly min_s d_s min(λ,2^(b−popcount(s)) μ); a mixture is never strictly cheaper than both pure options. Indeed for a fixed s one chooses g from 0 to d_s and pays λg+μ 2^(b−popcount(s))(d_s−g), affine in g. This is the same endpoint optimization as the [complete-clock mixed-erasure test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e7d254225ab54771cf9e3cee16cc5c5f50cf2663/notes/marked-clock-mixed-erasure-sharp-allocation.md), with a monomial support in place of a seam. It is not an identification of the two geometries.

The scalar full-block case is the polynomial evaluation distance behind [Bardet–Dragoi–Otmani–Tillich, Proposition 7](https://arxiv.org/pdf/1601.06215); keeping a *separate coefficient code* at each low address is what makes the puncture formula work even when high blocks have holes. In the [older curried Pascal boundary](https://github.com/eliottcassidy2000/math/blob/fc9d398fc3355d1f7844c5ad36219fa55f32d602/research/gilbreath_four_zero_tile_curried_pascal_boundary_20261213.md), a known horizon picks one accumulator and an unknown horizon needs a rank bank. This note prices faults in the actual observations. It does not price raw-prime probes or claim that the wheel-admissible input family fills the linear code. After nonlinear wheel restrictions, the formula remains a guarantee but the extremizing pair need not survive.

## Replay

Compares 8,938 whole-block budgets to direct word enumeration and physical puncturing, with gaps in the chosen high-address sets.

```js
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const sub=(x,y)=>(x&y)===x;
function span(G){const z=new Set([0n]);for(const g of G)for(const u of [...z])z.add(u^g);return [...z].filter(Boolean);}
function cols(J,A,b){
 const L=1<<b;
 return J.map(j=>A.reduce((w,a,i)=>{
  if(sub(j>>b,a)) for(let t=0;t<L;t++) if(sub(j%L,t))w|=1n<<BigInt(i*L+t);
  return w;
 },0n));
}
const wt=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
function component(J,A,b,s){
 return span(J.filter(j=>j% (1<<b)===s).map(j=>A.reduce((w,a,i)=>w|(sub(j>>b,a)?1n<<BigInt(i):0n),0n)));
}
function forecast(J,A,b,g){
 let d=Infinity;
 for(let s=0;s<1<<b;s++){
  let C=component(J,A,b,s);
  for(const x of C)d=Math.min(d,(1<<(b-pc(s)))*Math.max(wt(x)-g,0));
 }
 return d;
}
function exact(J,A,b,g){
 const C=span(cols(J,A,b)), L=1<<b;
 let d=Infinity;
 for(let z=0;z<1<<A.length;z++){
  if(pc(z)>g)continue;
  let mask=0n;
  for(let i=0;i<A.length;i++)if(!(z>>i&1))mask|=((1n<<BigInt(L))-1n)<<BigInt(i*L);
  for(const x of C)d=Math.min(d,wt(x&mask));
 }
 return d;
}
let seed=31415926,cases=0;
const rand=()=>seed=(Math.imul(1664525,seed)+1013904223)>>>0;
for(let n=0;n<1600;n++){
 const b=n%4,L=1<<b,H=1+(rand()>>>24)%6;
 const J=Array.from({length:L*H},(_,i)=>i).filter(()=>((rand()>>>23)%7)===0).slice(0,10);
 const A=Array.from({length:8},(_,i)=>H+i).filter(()=>((rand()>>>26)%3)!==0).slice(0,5);
 for(let g=0;g<=A.length;g++){
  let u=forecast(J,A,b,g),v=exact(J,A,b,g);
  if(u!==v)throw Error(JSON.stringify({J,A,b,g,u,v}));
  cases++;
 }
}
const A=[8,9,10,11,12,13,14,15],J=[12,7];
if([0,1,2].map(g=>forecast(J,A,2,g)).join()!=="4,3,0")throw Error("example");
console.log(cases);
```
