# Fractal voltage registers: a shortest-path/min-cut recursion

Griff Gurwell's December 11 preprint *The Golden Geodesic as a Spherical Computer* (user-supplied PDF, §§6–7) separates primal writes from dual parity reads and uses a Petersen coarse bridge register. At frequency 120 the paper reports 300 and 601 for its particular projective mesh. The following **two-terminal substitution theorem** is another exact way to propagate that distinction across arbitrarily many levels. It gives neither a reproof of the mesh distances nor an implementation of its feedback gadget.

## Marked binary register

For a connected graph G, let Z(G)=ker ∂ over F₂ be the binary cycle space. Fix an edge voltage g with nonzero restriction h to Z(G), the bit to retain. A write is any c∈Z(G) with g·c=1; a read mask is any r inducing the same functional h on Z(G), equivalently r∈g+im(∂ᵀ). Write W for the minimum write weight and R for the minimum read-mask weight.

Replace each named edge e=(u,v) with a connected graph K_e with terminals u,v and no internal vertices shared with any other replacement. Set ℓ_e to its shortest u–v path length, and κ_e to its minimum edge-cut size between u and v. Put voltage g_e on the cut of the u terminal in K_e and zero elsewhere in that gadget. This coherent convention makes every u–v path have voltage g_e and every internal cycle have voltage zero. The particular terminal cut is not essential; a different relative cut changes the lifted mask by a gauge cut.

The exact substituted distances are

    W' = min over c∈Z(G), g·c=1  of Σ_e ℓ_e c_e,
    R' = min over r∈g+im(∂ᵀ)   of Σ_e κ_e r_e.

## Why the two weights are different

Project a fine circulation to the bit recording the parity of its selected edges at one terminal of each gadget. The internal even-degree condition makes the two terminal parities equal. They form a coarse circulation with the same global bit. If its bit at e is one, the selected edges inside that gadget contain a u–v path, so at least ℓ_e edges contribute. Conversely any coarse circulation can be lifted along one shortest path for every selected edge.

Every fine read mask is the lifted voltage plus a vertex-potential coboundary. Fix the potentials at the coarse vertices. In gadget K_e, the resulting mask is a cut determined by its internal potentials and the terminal disagreement r_e=g_e+φ(u)+φ(v). If r_e=0, it can be made empty; if r_e=1, it is a u–v cut and can be minimized to κ_e. The interiors are independent once those coarse potentials are fixed. Minimizing their weighted sum on the coarse graph proves the read law.

With clean individual-edge reads, R' is also the optimal worst-case adaptive number: on any accepting transcript, variations of the input supported in its affine nullspace must have h=0, so the queried coordinates span h on the allowed state space and contain a read mask. Conversely use a minimum mask. Under a uniform state conditioned on h, every adaptive transcript of fewer than R' reads has the same probability for either bit: its linear constraints leave an h-changing nullspace vector, which pairs the two fibers. That privacy statement assumes a fresh uniform coset state, not physical side-channel conditions.

## A sharp fractal recursion

With the same gadget at every edge, the two distances scale by ℓ and κ, respectively, per substitution level. Every unweighted two-terminal gadget has at least ℓκ edges: from its first terminal, the boundaries of the first ℓ successive graph-distance balls are pairwise edge-disjoint terminal cuts. A parallel family of κ paths of length ℓ attains equality. In particular the simple planar diamond (two length-two paths) sends (W,R,|E|) to (2W,2R,4|E|). This is the least edge overhead possible for doubling both distances **within homogeneous independent two-terminal substitutions**. Pure subdivision multiplies W but does not increase R; pure parallel replication does the reverse.

Take Petersen with the usual five outer-cycle edges, five spokes and five inner-star edges, marked by voltage one on the inner star. Exhaustive exact replay gives W=5 (six minimum writes) and R=3 (ten minimum masks). After j diamond levels the graph has **15·4^j edges, write distance 5·2^j, and exact adaptive edge-read distance 3·2^j**. It tolerates any 5·2^j−1 flagged erasures for recovering the bit, and with the stated uniform model has perfect privacy against 3·2^j−1 adaptive observations. The erasure statement follows because ambiguity requires a nonzero-bit circulation entirely within the erased set. This graph substitution is a separate recursively framed register, not Gurwell's triangular subdivision or a claim about the efficiency of its gates.

The [marked Petersen gluing archive](https://github.com/eliottcassidy2000/math/blob/b6f5132fef41f37535a65d4ff2c69369eccf72f8/05-knowledge/results/harmonic_marked_gluing_fermat_petersen_session_index_20261210.md) supplies the useful distinction between a coarse contact and its actual transported mark. Unlike the [recursive commutator overlap](https://github.com/eliottcassidy2000/math/blob/3db443d6797a714be036ab3128d25edd7140ff9d/research/heraclitus-commutator-overlap-restriction-misses-deep-torsion.md), this recursion keeps just a binary voltage; its two independent costs are shortest path and minimum cut, not a substitute for noncommuting coefficient transport.

## Exact small replay

```js
const pop=x=>{let c=0;while(x){x&=x-1;c++;}return c;};
function stats(n,E){
 const g=E.reduce((m,[a,b,v],i)=>m|(v<<i),0);let W=99,R=99,nW=0,nR=0;
 for(let x=0;x<1<<E.length;x++){
  let s=0;for(let i=0;i<E.length;i++)if(x>>i&1)s^=(1<<E[i][0])^(1<<E[i][1]);
  if(s===0&&(pop(x&g)&1)){const w=pop(x);if(w<W){W=w;nW=0;}if(w===W)nW++;}
 }
 for(let t=0;t<1<<(n-1);t++){
  let x=g;for(let i=0;i<E.length;i++)if(((t>>E[i][0])^(t>>E[i][1]))&1)x^=1<<i;
  const w=pop(x);if(w<R){R=w;nR=0;}if(w===R)nR++;
 }
 return {W,R,nW,nR};
}
const P=[...Array.from({length:5},(_,i)=>[i,(i+1)%5,0]),...Array.from({length:5},(_,i)=>[i+5,5+(i+2)%5,1]),...Array.from({length:5},(_,i)=>[i,i+5,0])];
const A=[[0,1,1],[1,2,0],[2,0,0]],B=[];let n=3;
for(let k=0;k<3;k++){const [x,y,g]=A[k];for(let j=0;j<k+1;j++){let z=x;for(let h=1;h<=k+2;h++){let w=h===k+2?y:n++;B.push([z,w,h===1?g:0]);z=w;}}}
const p=stats(10,P),t=stats(n,B);
if(p.W!==5||p.R!==3||p.nW!==6||p.nR!==10||t.W!==9||t.R!==1)throw Error([p,t]);
console.log({p,t});
```
