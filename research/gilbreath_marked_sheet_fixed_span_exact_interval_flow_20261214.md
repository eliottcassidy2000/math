# Marked-sheet robustness with fixed prime spans is an exact flow problem

[Euler's physical integer box](https://github.com/eliottcassidy2000/abstract-structures/blob/27d2199761f878581e24ed8bf025903b74aa9597/cards/marked-ray-escape/gilbreath-negative-sheet-integral-robustness.md) preserves only the sum modulo two. If two prime labels are held fixed, the gaps between them preserve their sum **exactly**. Add any number of such interval span constraints, even overlapping. Without asserting that the resulting integer tape is prime, one gets a different, exactly solvable robustness test.

On a strict negative sheet, a row with margin m has new margin m−(Σσ_j δ_j)/2, where σ_j∈{−1,+1}, and δ_j changes driver d_j. At box radius k, put ℓ_j=min(k,d_j) and constrain −ℓ_j≤δ_j≤k. If positive gaps are required, replace d_j by d_j−1 in this bound. Always enforce Σδ_j=0; exact conservation, not a residue observation, preserves the lift parity.

## A single span and landmark blocks

For the full interval alone, put P={j:σ_j=+1}, N={j:σ_j=−1}. Then

    maximum spent margin = min( k|P|, Σ_(j∈N) ℓ_j ).

Indeed Σσδ=2Σ_(j∈P)δ; the positive side can accept at most k|P| while the negative side can donate at most Σℓ_j. Any smaller integer quantity can be allocated to both sides independently using the allowed coordinate boxes. To touch or cross a comparison row with margin m, the least moved mass is ceil(m), if the capacity is large enough. This takes total absolute perturbation 2ceil(m), and no other move with fixed sum can use less. Integer labels at fixed landmark positions give disjoint span blocks; capacities then sum over the blocks, with the same proof. For d=(6,0,0), sign sheet (−,+,+), the parity-only first radius is 2, while fixed total span first fails at radius 3. A fixed-span witness there is d'=(3,3,0). This fixture permits zero drivers; it is not a prime realization.

## Interleaved span readings: a min-cost transshipment

An observed span [l+1,r] enforces Σ_(j=l+1)^r δ_j=0. Let z_i=Σ_(j≤i)δ_j. Merge prefix positions l and r for every such constraint and also merge 0 and n. If v_i is the resulting component containing i, write δ_j=z_(v_j)−z_(v_(j−1)). Add directed arcs

    v_(j−1) -> v_j   cost k,
    v_j -> v_(j−1)   cost ℓ_j.

The potential constraints are z_head−z_tail≤arc cost. Their objective Σσδ is b·z, where every driver contributes +σ to its head and −σ to its tail. If an edge is a loop it contributes zero to the objective and may be discarded. The dual is **minimum-cost nonnegative flow with net inflows b**, since summing the tightness inequalities against a flow bounds b·z by its cost. The signed supplies sum to zero and the graph is connected with both arc directions. LP duality gives equality, and the directed incidence constraint matrix is totally unimodular. The base potential may be pinned at zero without changing the objective (all others shift with it). Thus both the optimum flow and an attaining driver perturbation may be taken integral. Operationally take optimal residual potentials of a min-cost flow, gauge the starting prefix to zero, and take their differences to reconstruct the witness. For varying k this yields a monotone exact threshold; total conservation gives a finite search cap of Σd_j because no coordinate need exceed that mass. If all rows are below threshold even there, no physical fixed-span breaking perturbation exists.

This tractability is not a contradiction to [the hardness of overlapping parity interval reads](https://github.com/eliottcassidy2000/abstract-structures/blob/be2ee81e3f6edd07272ce2b133fca8581f7c0e11/cards/marked-ray-escape/gilbreath-overlapping-band-prefix-cut.md). Modular reads identify *binary phases* with frustrated paid edges; exact span equalities leave integer potentials and two-sided linear capacities. It is the conservation law retained on the overlaps, not geometry alone, that yields the flow problem. The result concerns perturbations of a marked periodic model, not their realization by consecutive primes and not a Gilbreath proof.

Archive transfers: [Ising degree flow](https://github.com/eliottcassidy2000/math/blob/1e10e55beb6287df95901a475b81ab9527d28561/04-computation/deep_connections.py) suggested changing the conserved frame before applying the local margin calculation; the [Vitali–Brouwer equioscillation notes](https://github.com/eliottcassidy2000/math/blob/5e0417912f708be1c3138f1c4f8beeb477f60cf0/07-reflections/the-vitali-wall-brouwer-equioscillation-and-the-cyclotomic-core-construction.md) suggested producing an attaining witness, not merely bounding the margin; and the [Pollock/LRC exact relation notes](https://github.com/eliottcassidy2000/math/blob/30e345e2e0ffd69fbe6a1e02b4ef4265e5e9cbaa/07-reflections/the-lrc-singular-series-kps6.md) suggested distinguishing true equality constraints from congruences on a shared register. No inference from those separate conjectures is used.

Replay: 1,536 constrained/unconstrained span boxes, comparing exact primal enumeration with the dual transportation value. The replay uses shortest paths and a small matching DP for the integral unit supplies, not as the polynomial-time implementation for large supplies.

```js
function weights(d,S,k,rr){
 const n=d.length,par=Array.from({length:n+1},(_,i)=>i);
 const root=i=>par[i]===i?i:par[i]=root(par[i]);
 for(const [l,r] of [[0,n],...rr])par[root(l)]=root(r);
 let roots=[...new Set(par.map((_,i)=>root(i)))],v=Array.from({length:n+1},(_,i)=>roots.indexOf(root(i))),m=roots.length;
 let D=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>i===j?0:Infinity)),b=Array(m).fill(0);
 for(let i=0;i<n;i++){let x=v[i],y=v[i+1];D[x][y]=Math.min(D[x][y],k);D[y][x]=Math.min(D[y][x],d[i],k);b[x]-=S[i];b[y]+=S[i];}
 for(let j=0;j<m;j++)for(let i=0;i<m;i++)for(let h=0;h<m;h++)D[i][h]=Math.min(D[i][h],D[i][j]+D[j][h]);
 const give=[],get=[];
 for(let i=0;i<m;i++)for(let j=0;j<Math.abs(b[i]);j++)(b[i]>0?get:give).push(i);
 let f=Array(1<<get.length).fill(Infinity);f[0]=0;
 for(let z=0;z<f.length;z++){
  let i=0;for(let m=z;m;m&=m-1)i++;
  for(let j=0;j<get.length;j++)if(!(z>>j&1))f[z|(1<<j)]=Math.min(f[z|(1<<j)],f[z]+D[give[i]][get[j]]);
 }
 let ex=-Infinity,z=[0];
 function rec(i,o){
  if(i===n){if(!z[i]&&rr.every(([l,r])=>z[l]===z[r]))ex=Math.max(ex,o);return;}
  for(let x=-Math.min(k,d[i]);x<=k;x++){z[i+1]=z[i]+x;rec(i+1,o+S[i]*x);}
 }rec(0,0);
 if(f.at(-1)!==ex)throw Error(JSON.stringify({d,S,k,rr,f,ex}));
 if(!rr.length){const P=S.reduce((v,s)=>v+(s>0?k:0),0),N=S.reduce((v,s,i)=>v+(s<0?Math.min(k,d[i]):0),0);if(2*Math.min(P,N)!==ex)throw Error("span");}
 return f.at(-1);
}
let a=734;const rand=m=>(((a=(Math.imul(1664525,a)+1013904223)>>>0)>>>8)%m);
for(let i=0;i<768;i++){
 const n=2+rand(5),d=Array.from({length:n},()=>rand(7)),S=d.map(()=>rand(2)?1:-1),k=rand(3),rr=[];
 for(let q=rand(9);q>0;q--){const l=rand(n),r=l+1+rand(n-l);rr.push([l,r]);}
 weights(d,S,k,[]);weights(d,S,k,rr);
}
console.log(1536);
```
