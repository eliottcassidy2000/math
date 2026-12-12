# Ternary line gluing: one-phase attachments add no red excess
December 12, 2026. [Kaczynski's common-line gluing](kaczynski_erdos151_ternary_common_line_palette_gluing_20261212.md) preserves existence and phase budget. Its color-swap step can change the red count. Using the geometry of the six words, equivalently [Shannon's marked hexagon](shannon_erdos151_ternary_hexagon_palette_fourier_glue_20261212.md), gives a different rule that preserves the **exact optimum** under one-phase attachments, even when the central seam itself has two reds on some lines. This is the palette analogue of the [older two-port re-marking problem](fresh_remarking_quotient_and_divisor_arrangements_20261026.md): it matters that the available choice is marked, not only how many choices there are.

## Exact cost theorem

Let V₀ contain a selected line direction t. Add finitely many blocks Vᵢ=L⊕Wᵢ, L=F₃t, with their Wᵢ independent modulo V₀. Each added block contains [t] and admits a linear form fᵢ nonzero on every selected direction, normalized by fᵢ(t)=1. Write V=V₀⊕⊕Wᵢ, q=|V|/|V₀|, and let d be the number of added opposite direction pairs other than [t]. For each phase-rank cap p (invariance under a subgroup of index at most 3^p), let R_p be the fewest reds in a legal palette; allow p=∞ for no restriction. Then

    R_p(V) = q R_p(V₀) + d |V|/3.

Here legal means one or two red edges on each triangle. Every selected physical edge belongs to a pure directional triangle. In particular, on K4-free hosts this gives the usual #151 selector, not a proof of the unrestricted conjecture. The equality also handles nonexistence: a palette on V would necessarily restrict to one on V₀ at no greater rank. One-phase attachments on other selected directions can be added in subsequent steps.

For the lower bound, restrict to the q cosets of V₀. An invariant palette of codimension at most p restricts to one of codimension at most p on each of these cosets, by intersecting its period subspace with V₀. Each coset costs at least R_p(V₀). Each other direction partitions its |V| edges into |V|/3 pure triangles and must spend at least one red on each.

For equality define the linear retraction

    P(v₀+Σ wᵢ) = v₀ + (Σ fᵢ(wᵢ))t.

Copy the central palette through P on the central directions, so each coset has exactly the original budget. Every added direction projects to a nonzero multiple of t. On each central t-line choose one of its red edges B. For an edge in a noncentral direction, color it red exactly if its projected unordered edge is B on its projected t-line. In every coset of an attached block, all images lie on one central t-line; P reads its three phase points properly, since fᵢ is nonzero on every direction. Thus a triangle using no seam edge has exactly one red. A mixed triangle with a seam edge projecting to B has that edge red and its two other edges blue. If the seam projects elsewhere, one of the other edges projects to B and the third is blue. Pure seam triangles have their original legal word. No triangle crosses different blocks: a nonzero Wᵢ coordinate must appear in at least two of its three summing steps, and one step cannot belong to two transverse blocks. Each added direction now uses exactly one red on each pure triangle.

To preserve rank, suppose the original period space is K≤V₀. It intersects L trivially because t-translation on a t-line would make its word monochromatic. Therefore K acts freely on the set of t-lines, so choose their marked red edges equivariantly by taking one choice per orbit and translating it. The entire lifted palette is invariant under P⁻¹(K), of the same codimension; the construction does not require the central seam word to have a constant red count.

## Connected ternary example

Use the [81-vertex connected degree-16 core](erdos151_ternary_degree16_connected_orbit_exact_red_budget_erdos_20261212.md), whose nine-phase minimum is 225. Attach k ternary planes, each with three directions t,uᵢ,t+uᵢ, intersecting one another and the central block only in the marked direction. A one-phase form reads t and uᵢ both as 1. The resulting 81·3^k vertices have an exact nine-phase minimum

    3^k (225 + 54k).

Its unrestricted minimum is likewise 3^k(R_∞(V₀)+54k), so the remaining central uncertainty transfers at known scale rather than introducing new defect sources. In particular the 243- and 729-vertex cases have nine-phase minima 837 and 2,997.

## Replay

Checks all six seam words on a one-phase plane (162 triangles), then builds and audits all 14,904 triangles of the two explicit examples. It checks separately that each attached direction uses exactly one red per pure triangle on average, which by the triangle tests forces equality on every pure triangle.

```js
const mod=x=>(x%3+3)%3,dig=(x,i)=>Math.floor(x/3**i)%3;
const ds=[1,3,4,9,10,27,30,37],row=['000001011','010001001','101100000','000100011','110000100','110001001','000110100','001010001'];
const base=(s,x)=>+row[ds.indexOf(s)][mod(dig(x,0)+dig(x,1))+3*mod(dig(x,0)+dig(x,2)+dig(x,3))];
let local=0;
for(let word=1;word<7;word++){
 const B=word&-word, P=[1,3,4],add=(a,b)=>mod(dig(a,0)+dig(b,0))+3*mod(dig(a,1)+dig(b,1));
 const E=Array.from({length:9},()=>new Map());
 for(let x=0;x<9;x++)for(const s of P){
  let y=add(x,s),t=mod(dig(x,0)+dig(x,1)),v=mod(dig(y,0)+dig(y,1)),start=v===mod(t+1)?t:v;
  const r=!!((s===1?word:B)>>start&1);E[x].set(y,r);E[y].set(x,r);
 }
 for(let x=0;x<9;x++)for(const [y,a] of E[x])if(y>x)for(const [z,b] of E[x])if(z>y&&E[y].has(z)){
  const k=Number(a)+Number(b)+Number(E[y].get(z));if(k!==1&&k!==2)throw Error('local');
  local++;
 }
}
function lift(k){
 const dim=4+k,n=3**dim;
 const add=(a,b)=>Array.from({length:dim},(_,i)=>mod(dig(a,i)+dig(b,i))*3**i).reduce((x,y)=>x+y,0);
 const project=x=>x%81-dig(x,0)+mod(dig(x,0)+Array.from({length:k},(_,i)=>dig(x,i+4)).reduce((a,b)=>a+b,0));
 const S=ds.concat(Array.from({length:k},(_,i)=>[3**(4+i),1+3**(4+i)]).flat());
 const E=Array.from({length:n},()=>new Map());let reds=0,tri=0;
 const per=new Map(S.map(s=>[s,0]));
 for(let x=0;x<n;x++)for(const s of S){
  const y=add(x,s),z=project(x),w=project(y);let r;
  if(ds.includes(s))r=base(s,z);else{
   const a=dig(z,0),b=dig(w,0),start=b===mod(a+1)?a:b, q=z-a;
   const B=[0,1,2].find(i=>base(1,q+i));r=Number(start===B);
  }
  E[x].set(y,r);E[y].set(x,r);reds+=r;per.set(s,per.get(s)+r);
 }
 for(let x=0;x<n;x++)for(const [y,a] of E[x])if(y>x)for(const [z,b] of E[x])if(z>y&&E[y].has(z)){
  const r=a+b+E[y].get(z);if(r!==1&&r!==2)throw Error('lift');tri++;
 }
 if(reds!==3**k*(225+54*k)||S.slice(8).some(s=>per.get(s)!==n/3))throw Error('budget');
 return {k,n,reds,tri};
}
console.log({local,examples:[lift(1),lift(2)]});
```
