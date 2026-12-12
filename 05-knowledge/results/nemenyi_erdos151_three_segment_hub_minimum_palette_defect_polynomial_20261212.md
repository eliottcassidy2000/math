# Equal minimum red cost can hide different numbers of palettes

This extends [Heraclitus's two-seam hardness construction](https://github.com/eliottcassidy2000/math/blob/ac3370425309888f51d5ef147f8c9a619836b7d9/05-knowledge/results/heraclitus_erdos151_two_seam_core_minimum_red_hardness_20261212.md). For a simple isolate-free source graph H, replace each edge by a three-segment path and add a hub adjacent to every vertex. All maximal cliques are triangles. A palette is legal iff each triangle has one or two red edges. We count **only minimum** legal palettes, distinguishing the triangles with two reds. This does not settle Erdős #151.

## Exact defect polynomial
Write e(B) for the edges induced by B⊆V(H), α=α(H), and let z mark one triangle with two reds. Then the minimum-palette defect polynomial is

    F_H(z) = Σ_{T: |T|−e(T)=α} (2+z)^{e(T)} (1+2z)^{e(V−T)}.

In particular F_H(0) counts exactly-one minimum palettes and F_H(1) counts all minimum palettes. The two classes have the same optimal value n+m−α but different counts in general.

For the proof, T denotes the original vertices with blue spokes. Fix these endpoint colors. On each path u–a–b–v, the two interior spokes and the three base edges form a private five-bit table. Under the legal palette rule the minimum extra costs and their defect polynomials are:
- Both endpoints blue: cost two, polynomial 2+z. Use the a-spoke and the bv base, or the b-spoke and the ua base (both exact-one); alternatively use both interior spokes, doubling only the middle triangle.
- Exactly one red endpoint: cost one, polynomial 1. If u is red, only the b-spoke covers both remaining triangles, and vice versa.
- Both endpoints red: cost one, polynomial 1+2z. The ab base covers the middle triangle exactly, or either interior spoke also doubles the adjacent end triangle.

The table is exhaustive: with two blue endpoints, two private reds must cover the three triangles; either both are the two interior spokes, or precisely one is an interior spoke with the remaining triangle covered by its base. With two red endpoints the three stated choices are exactly the three edges of the middle triangle. The local minima are independent across paths, so the total exact endpoint cost is n+m−|T|+e(T). A global minimizer must have |T|−e(T)=α and use only minimum rows of the private tables; multiplying and adding gives the formula. Moreover any maximizing T induces only isolated vertices and disjoint edges: removing a vertex of degree at least two would increase |T|−e(T). Equivalently it has α components, every component an isolate or an edge.

## Regular sources: exact defect ceiling and equality test

If H is d-regular with d≥2, put k=e(T) for a maximizing T. Then |T|=α+k and degree counting gives e(V−T)=m−dα−(d−1)k. Thus the maximum possible number of doubled triangles is **m−dα**: the contribution at T has degree m−dα−(d−2)k, and a maximum independent T attains the ceiling. All intermediate counts from zero to the ceiling occur because the same independent T supplies (1+2z)^{m−dα}.

Consequently every minimum palette is exact-one **iff H is bipartite** in this regular family. An independent set of size n/2 saturates all edges, giving bipartiteness, and regular bipartite components have equal-sized sides. In that case k=0 since e(V−T)≥0 forces it; e(V−T)=0 too. The optimum palettes are in bijection with choices of one side per connected source component, exactly 2^{c(H)}. On the other hand for the subcubic source K₄ the polynomial is 16+54z+60z²+32z³: **16** exactly-one optima versus **162** unrestricted optima, with the same minimum of nine reds (n+m−α).

## Cross-archive leads
- Heraclitus's **814** labeled source checks echo the **814** sites in an [archived Gilbreath prime-wheel descendant](https://github.com/eliottcassidy2000/math/commit/051cb15167610892430e145f6c84b63630a38e75). The shared number is only a coincidence; the structural test is whether keeping the doubled-triangle generating variable here plays the same role as keeping the defect location in a wheel replay.
- Hardy's **39** relative displacements for the same-direction defect pairs echo both March's [forbidden H=39 at order six](https://github.com/eliottcassidy2000/math/commit/8081fe5eccdf2182525c76dbb4f481b3f71d3461) and its unrelated appearance in the [trace of powers of the tribonacci transfer matrix](https://github.com/eliottcassidy2000/math/commit/217e7fd3aa14b5b4c449f64b063161460c783e8c). A finite orbit count, a forbidden count, and a matrix trace are three different statements. The transferable question is which defect statistics survive projection to orbit totals.

## Exact replay
The independent five-bit check and graph sweep reproduce the full polynomial on 814 labeled sources (18 regular of degree at least two), including the subcubic K₄ example.

```js
const pc=x=>x?1+pc(x&(x-1)):0;
const mul=(a,b)=>{let c=Array(a.length+b.length-1).fill(0);
  for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;};
const opts=Array.from({length:4},(_,ends)=>{
  let cost=6,p=[0,0,0,0];
  for(let q=0;q<32;q++){
    const s=[ends&1,q&1,q>>1&1,ends>>1&1];
    const t=[0,1,2].map(j=>s[j]+s[j+1]+(q>>(j+2)&1));
    if(t.some(x=>x===0||x===3))continue;
    const k=pc(q); if(k>cost)continue;
    if(k<cost){cost=k;p.fill(0);}
    p[t.filter(x=>x===2).length]++;
  }
  while(!p.at(-1))p.pop(); return [cost,p];
});
let graphs=0,cubic=0,regular=0,k4;
for(let n=2;n<=5;n++){
  const E=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)E.push([a,b]);
  const all=(1<<n)-1;
  for(let mask=0;mask<1<<E.length;mask++){
    const F=E.filter((_,j)=>(mask>>j)&1), d=Array(n).fill(0);
    for(const [a,b] of F){d[a]++;d[b]++;}
    if(d.includes(0))continue;
    let alpha=0;
    for(let t=0;t<=all;t++)if(F.every(([a,b])=>!((t>>a&1)&&(t>>b&1))))alpha=Math.max(alpha,pc(t));
    let best=Infinity, found=[], expect=[];
    function add(a,b){b.forEach((x,j)=>a[j]=(a[j]||0)+x);}
    for(let s=0;s<=all;s++){
      let cost=pc(s), p=[1], h=0,k=0;
      for(const [a,b] of F){
        const q=(s>>a&1)+2*(s>>b&1);
        const [c,z]=opts[q];cost+=c;p=mul(p,z);
        if(q===0)k++;if(q===3)h++;
      }
      if(cost<best){best=cost;found=[];}if(cost===best)add(found,p);
      if(n-pc(s)-k!==alpha)continue;
      let v=[1];for(let j=0;j<k;j++)v=mul(v,[2,1]);for(let j=0;j<h;j++)v=mul(v,[1,2]);add(expect,v);
    }
    if(best!==n+F.length-alpha||JSON.stringify(found)!==JSON.stringify(expect))throw Error([n,mask]);
    if(d.every(x=>x===d[0])&&d[0]>=2){
      if(found.length-1!==F.length-d[0]*alpha)throw Error("regular degree");
      regular++;if(d[0]===3)cubic++;
    }
    if(n===4&&F.length===6)k4=found;
    graphs++;
  }
}
const ans={graphs,regular,cubic,k4};
if(graphs!==814||JSON.stringify(k4)!=="[16,54,60,32]")throw Error(JSON.stringify(ans));
console.log(ans);
```
