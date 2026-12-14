# The dyadic wall comparison ledger is the Boolean face incidence map

[Euler's mod-four comparison ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/ba001c5b512d5a4cfac1dee884641d40194fb30b/cards/marked-ray-escape/gilbreath-dyadic-wall-mod-four-marked-signs.md) pairs neighboring source coefficients at the comparison layer nearest the sources. Every other layer has an exact face dictionary, and the image and rank of any set of full layers can be written without elimination.

Use P=2^r source cells indexed by binary words of length r, and P−1 comparison steps to one wall output. Hold the numerical sources fixed and compare two frozen sign assignments. Regard coefficient differences divided by 2 and reduced mod 2 as a binary mask on the sources.

## The precise dictionary

At step u from the sources, 1≤u<P, the toggled gate i (0≤i<P−u) contributes the coefficient mask of the polynomial
```
binom(P−1−u,i) * Z^i * (1+Z)^u       over F_2.
```
The path segment from the gate to the wall has the binomial prefactor. Both incoming edges at the gate flip; the two segment counts on the source side add to the u-th Pascal row. All contributions add over F_2 because products of two sign changes carry a factor of four; neither this formula nor its rank assumptions require an all-positive reference sign table.

Lucas gives an active gate exactly when i & u = 0. Then the polynomial marks the subcube obtained by letting precisely the one-bits of u vary and fixing all other bits to i. There are 2^(r−popcount(u)) such faces at layer u, mutually disjoint, making that expression its exact rank. Across all layers there are 3^r−2^r active gates: sum over nonempty u of 2^(r−popcount(u)). Inactive gates do not contribute at this digit.

## Exact combined rank and attainable masks

Fix any collection U of comparison steps and allow all gates at those steps. Identify a source mask with its Boolean function on the r bits. At step u the span consists precisely of functions independent of coordinates named by u, because the faces partition the cube. In the unique squarefree Boolean polynomial expansion, this span has basis the monomials x_S with S disjoint from u. Therefore
```
rank(U) = #{ S⊆{0,…,r−1} : S misses the one-bits of at least one u∈U }.
```
The inaccessible monomials are exactly the hitting sets of the enabled step supports. This gives the entire image, not just a cardinality.

The steps u=1,2,4,…,P/2 already generate all even-weight masks; their active gates are exactly the coordinate edges of the r-cube. No combination can flip a lone coefficient bit, since every comparison face has even cardinality. If only axis steps from a subset B are enabled, the image is even-weight on each component of the B-dimensional coordinate cubes. With all axis steps, the minimum number of **axis-gate** toggles for even target support T is the minimum weight of a perfect matching on T in Hamming distance. Indeed an edge set with odd-degree set T decomposes into joining paths and removable cycles; conversely take a minimum matching and XOR shortest joining paths. Higher-dimensional comparison faces can reduce that price if enabled, so this does not assert the same price for unrestricted layers.

For even defect sources 2y_i, the resulting change in the wall read mod 8 is 4 times the dot product of the perturbation mask with y mod 2. The axis toggles can change it exactly when the source parities are not constant on their coordinate components. This is an exact ledger for frozen sign edits. Actual consecutive-prime comparisons need not permit any prescribed edit, and this supplies no integer wall bound or proof that its residue is 1.

## Exact replay

Direct signed transport checks every individual gate up to 32 sources and compares the ranks of 1,000 exact layer banks with the Boolean formula.
```js
const pop=x=>{let a=0;for(;x;x&=x-1)a++;return a};
function row(P,mask){
 let C=Array.from({length:P},(_,j)=>Array.from({length:P},(_,i)=>+(i===j)));
 for(let u=1;u<P;u++)C=C.slice(1).map((v,i)=>v.map((x,j)=>((x+C[i][j])*(mask(u,i)?-1:1))&3));
 return C[0];
}
function rank(A){const h=new Map();for(let a of A)while(a){const k=a.toString(2).length;if(h.has(k))a^=h.get(k);else{h.set(k,a);break}}return h.size}
let gates=0,banks=0,seed=1189;
const rnd=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let r=1;r<=5;r++){
 const P=1<<r, active=[],base=row(P,()=>false);
 for(let u=1;u<P;u++)for(let i=0;i<P-u;i++){
  const C=row(P,(v,j)=>v===u&&j===i);
  const got=C.reduce((b,c,j)=>b|BigInt(((c-base[j])&3)>>1)<<BigInt(j),0n);
  let want=0n;if(!(u&i))for(let j=0;j<P;j++)if((j&(P-1-u))===i)want|=1n<<BigInt(j);
  if(got!==want)throw Error('wrong face');if(want)active.push([u,want]);gates++;
 }
 if(active.length!==3**r-2**r||rank(active.map(([u,w])=>w))!==P-1)throw Error('global rank');
 for(let trial=0;trial<200;trial++){
  const U=new Set(Array.from({length:P-1},(_,i)=>i+1).filter(()=>rnd()>>>31));
  const goal=Array.from({length:P},(_,i)=>i).filter(i=>[...U].some(u=>!(u&i))).length;
  if(rank(active.filter(([u])=>U.has(u)).map(([u,w])=>w))!==goal)throw Error('layer rank');banks++;
 }
}
console.log({gates,banks});

```
