# Which two-bit Mondrian rivals can be actual nearby rectangles?

Fix the [labeled 24-piece Slaughter diagram and normalized box](https://github.com/eliottcassidy2000/abstract-structures/blob/53d0383b7f57aa1821f61af196c9949e9852c7c6/research/mondrian-24-two-axis-parity-sieve-and-sharp-reads.md), with heights divided by two, box 16128 × 6600 and normalized area A = 4,435,200. Keep the original tile-side parities and require each rival tile area to be A mod 4, but allow real integer area error at most E in either direction. The target is certification of the **published two-bit tile word**, not the full geometry. The first real geometric rival to that word occurs at **E=4608**. For 6300 ≤ E < 8436 the physical tile-report budgets are **8 clean, 9 with one erasure, 16 with one wrong report**, versus the formal mod-4 model's [9/12/19](https://github.com/eliottcassidy2000/math/blob/5837cbd70ecf281e27a4910784762c5f8ca8f616/research/mondrian-24-joint-two-bit-tile-fault-budgets.md). This differs from [conditioning on exact high-bit lifts](https://github.com/eliottcassidy2000/math/blob/58e0ed23550d98ae4a0331270537fa30ad297eca/research/ramanujan-mondrian-24-mod4-certification-by-lift-depth.md): the worlds here are positive, nearby and actually tile the box, but need not have equal areas.

## Exact binary-cut reduction

Each axis graph is connected and terminal coordinates are fixed. Equal side parities imply every coordinate displacement is even. As in the [integer stability calculation in full-height units](https://github.com/eliottcassidy2000/math/blob/63b52e47a9c2465335bb4e3f8dbdaad1e04e7e56/research/mondrian-24-sharp-integer-area-perturbation-threshold.md), the displacement width and height vectors satisfy Δw·Δh=0: widths are cuts and heights are divergence-free differences. If both sides move with the same nonzero sign, monotonicity on positive sides gives area error at least 2(w+h)-4. The minimum across tiles is 8436 in the **normalized** box. Below that strictly, all mixed products are nonpositive, so orthogonality forces every tile's mixed product to vanish separately.

The second-bit changes are exactly the cuts of the coordinate potentials divided by 2, reduced mod 2. The two cuts are edge-disjoint. A cut edge requires the unchanged opposite side to be even (otherwise its nonzero second-bit change alters the area mod 4), and its minimum error is twice that opposite side. Conversely, take any such pair of disjoint binary cuts. Move every coordinate marked 1 by +2, independently on each axis; the sorted coordinates stay strictly ordered because every adjacent gap initially exceeds 2. Two increasing axis reparameterizations preserve the actual tiling and incidence, and realize precisely the proposed cuts. Each changed tile's error is exactly twice its original opposite side. This proves both necessity and attainability for all cut pairs below 8436, without rounding approximate solutions or assuming residue representatives are positive.

## Exact replay and observation counts

Successive new words appear at 4608, 4620, 4800, 5280, 5600, 5632, 5760, 6300, 8400, in counts 1, 2, 4, 8, 16, 32, 64, 128, 4. The first mask is {11,12,13,16,18,21,22}, all width changes. The first pure half-height cut enters at 8400 and affects ten tiles; that cut can coexist with three nonzero width cuts. Those four words do not increase the budget because their union masks contain older minimal masks. There are 66 minimal masks throughout 6300 ≤ E < 8436. Example banks are {4,6,8,9,11,13,15,16} clean, {4,6,8,9,12,14,15,16,17} with an erasure, and {4,5,6,7,8,9,10,11,12,13,14,15,16,17,19,21} with a wrong report. A bank needs respectively 1, 2, or 3 hits on every disagreement mask; branching on a deficient mask is exhaustive. The particular width rival {11,12,14,18} has an actual E=5632 realization. Thus the bit-14 contradiction for that word cannot come from a combinatorial cut obstruction alone; the additional high-bit arithmetic is essential.

Three atlas transfers: [local edits versus reads](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) prices which physical queries touch an actual edit; here it becomes a cut hitting condition, not tournament sampling. [Signed mass in two-sheet trades](https://github.com/eliottcassidy2000/math/blob/965d37bb734f2472487d073f35611043c7065b37/research/mixed_prime_two_sheet_first_fraction_all_pairs_20261214.md) suggests using the signed conserved quantity before discarding signs; here it makes the two changes disjoint. [Radix trace versus error correction](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) distinguishes the actual observation alphabet from compatibility, as high-bit lifting and small geometric error cut down different rival sets. Euler’s [log-barrier flow residual](https://github.com/eliottcassidy2000/math/blob/08dc1a6b374aa87206ea9f9a083a55011923c55a/research/mondrian-positive-contact-diagram-log-barrier-and-stability.md) gives an independent continuous certificate; keeping integral parity is what makes the cut reduction exact.

~~~js
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]], H=[[0,5775],[0,3465],[0,315],[315,3465],[315,665],[665,3465],[665,1065],[1065,3465],[1065,1641],[1065,3945],[1641,2409],[1641,3945],[2409,3465],[2409,5225],[3465,5775],[3465,4125],[3465,6105],[3945,5225],[4125,5775],[4125,6600],[4125,6105],[5225,6105],[5775,6600],[6105,6600]];
const lengths=G=>G.map(([u,v])=>v-u), w=lengths(V),h=lengths(H);
const ids=m=>Array.from({length:24},(_,i)=>i+1).filter(i=>m>>i&1);
const pop=m=>ids(m).length;
const vertices=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
for(const G of [V,H])if(vertices(G).slice(1).some((x,i)=>x-vertices(G)[i]<=2))throw Error("order");
const bound=Math.min(...w.map((x,i)=>2*(x+h[i])-4));
function cuts(G,opp){
 const v=vertices(G), E=G.map(e=>e.map(x=>v.indexOf(x))), out=[];
 for(let p=0;p<1<<(v.length-2);p++){
  let m=0,e=0;
  E.forEach(([x,y],i)=>{if(((2*p>>x)^(2*p>>y))&1){
   m|=1<<i;e=Math.max(e,opp[i]%2?Infinity:2*opp[i]);
  }});
  if(e<bound)out.push({m,e});
 }
 return out;
}
const A=cuts(V,h),B=cuts(H,w),C=[];
for(const a of A)for(const b of B)if(!(a.m&b.m)&&(a.m|b.m))
 C.push({m:a.m|b.m,e:Math.max(a.e,b.e)});
const levels=[...new Set(C.map(x=>x.e))].sort((a,b)=>a-b);
const assert=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify(a));};
assert([bound,A.length,B.length,C.length],[8436,256,2,259]);
assert(levels,[4608,4620,4800,5280,5600,5632,5760,6300,8400]);
assert(levels.map(e=>C.filter(c=>c.e===e).length),[1,2,4,8,16,32,64,128,4]);
function cert(e){
 const Z=[...new Set(C.filter(c=>c.e<=e).map(c=>c.m))].sort((a,b)=>pop(a)-pop(b));
 const small=Z.filter((m,i)=>!Z.slice(0,i).some(x=>(x&m)===x));
 return [small.length,[1,2,3].map(q=>{
  for(let k=1;k<=24;k++){
   const seen=new Set,sol=new Set;
   function go(m,left){
    if(seen.has(m))return;seen.add(m);
    let z=small.find(x=>pop(x&m)<q);
    if(z===undefined){sol.add(m);return;}
    if(pop(z&m)+left<q)return;
    z&=~m;
    for(;z;z&=z-1)go(m|(z&-z),left-1);
   }
   go(0,k);if(sol.size)return [k,sol.size];
  }
 })];
}
assert(levels.map(cert),[[1,[[1,7],[2,21],[3,35]]],[3,[[2,20],[3,12],[5,15]]],[6,[[3,68],[4,8],[7,17]]],[10,[[4,148],[5,8],[9,13]]],[15,[[5,399],[6,8],[11,10]]],[27,[[6,957],[7,4],[12,2]]],[48,[[7,2030],[8,4],[14,3]]],[66,[[8,5315],[9,4],[16,3]]],[66,[[8,5315],[9,4],[16,3]]]]);
~~~
