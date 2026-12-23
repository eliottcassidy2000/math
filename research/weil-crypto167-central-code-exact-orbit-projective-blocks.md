# Exact central-code orbit prices and the projective block equality geometry

2026-12-23 · cyclic session 48/223 · 000167.
[Source README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000167-choiceless-cannot-solve-equations/README.md), read in full. It uses central commutators to price an orbit. We investigate the independent direct-product group model, not the actual grid construction, logic lower bound or Lean.

Let G be the direct product of n ordinary Heisenberg groups over F_p, with coordinates (x_i,y_i,z_i), multiplication z_i+z'_i+x_i y'_i. At p=2 each factor is D8 (not quaternion). Let Z=F_p^n be its center and V=G/Z=F_p^{2n}. Consider a transitive G-set, stabilizer H. Fix C=H∩Z and put W=C^⊥, r=dim W, a=number of nonzero columns of a generator matrix of W, equivalently the number of central coordinate generators moving the marked point. Denote U=HZ/Z.

**Theorem.** With this fixed C, the minimum orbit size is exactly p^{a+r}. Minimum-index stabilizers are classified by the projective column blocks of W:
- Each inactive coordinate contributes its full 2-dimensional quotient.
- Group active coordinates whose nonzero column vectors are projectively proportional. If block sizes are m_1,…,m_t, choose one Lagrangian of dimension m_j in a split 2m_j-dimensional weighted symplectic space for each block when p is odd.
- At p=2 choose one maximal totally singular space for the split quadratic form Σ_i x_i y_i on each block instead.
- Every such U has exactly p^{r(2n−a)} subgroup lifts H with H∩Z=C.

Consequently the exact number of stabilizers attaining minimum orbit size is
p^{r(2n−a)} ∏_j ∏_{i=1}^{m_j}(p^i+1) for odd p;
2^{r(2n−a)} ∏_j [2∏_{i=1}^{m_j−1}(2^i+1)] at p=2.
These count actual stabilizer subgroups, not their conjugacy classes or isomorphism classes of G-sets.

## Orbit lower bound and saturation

Commutators [u,v] in Z have local coordinates ω_i(u,v)=x_i y'_i−x'_i y_i. Since [H,H]⊆C, U is isotropic for all alternating forms B_w=Σ_i w_i ω_i, w∈W. At p=2 also require Σ_i w_i x_i y_i=0 on U (squares must belong to C). For odd p all group elements have exponent p, so no extra square condition.

Extend scalars to an infinite field K of characteristic p (e.g. rational function field), and select w_0∈W⊗K with every active coordinate nonzero. Such a vector exists because finitely many proper linear hyperplanes cannot cover K^r. Then B_{w_0} has radical dimension 2(n−a) and rank 2a. Its isotropic dimension bound is dim U≤2n−a. Therefore [G:H]=p^{r+2n−dim U}≥p^{r+a}. Achieve equality by taking all x-directions and zero y-directions on active coordinates, with full inactive planes. Inactive central generators lie in C and selected active translations commute and have order p, so the indicated subgroup is genuine. This already shows for a>0 the absolute minimum over all C with exactly a active coordinates is p^{a+1}, attained by a single central character of full active support.

## Why the entire projective code matters for equality

Equality forces U to contain the radical and to project to a Lagrangian L on active planes. Over K define T_w acting on plane i by w_i/(w_0)_i, so B_w(u,v)=B_{w_0}(T_w u,v). Simultaneous isotropy and L=L^⊥ imply T_w L⊆L for all w. All T_w commute and are diagonal. Their joint eigenspaces are precisely groups of coordinates whose column vectors in a basis of W are proportional; independent column functionals have some ratio differing. Choose a generic linear combination to separate these finitely many joint eigenvalues and use interpolation in that operator to get its eigenspace projections. Hence L splits by blocks. The decomposition descends over F_p: each block is a coordinate subspace over F_p, and the dimensions of intersections are unchanged by extension.

On a block all forms are multiples of one weighted nondegenerate alternating form. Each Lagrangian has dimension at most block size and the global equality forces equality in every block. Over F_2 proportional nonzero columns are identical, so the square condition reduces exactly to the split hyperbolic quadratic form on each block. Conversely any listed choice works for all B_w and all squares. This proves the classification of U.

For the lift count, work in G/C. The preimage of U is abelian because its commutators lie in C. It has exponent p (for p=2 by the square condition), so it is a vector space, and every complement to Z/C gives one allowable H/C. A fixed complement exists, and all others are graphs of linear maps U→Z/C. There are p^{r dim U} such maps. This argument also handles W=0 (empty product, only G itself at minimum).

## Counting individual blocks

Over odd p, count pairs of a Lagrangian and one line inside it and pass to the symplectic quotient by the line. Each line is isotropic; the ratio of line counts in ambient 2m and subspace m is (p^{2m}−1)/(p^m−1)=p^m+1. Recursing yields ∏_{i=1}^m(p^i+1).

For the binary split quadratic form q(x,y)=x·y on m+m dimensions, the number of nonzero singular vectors is (2^{m−1}+1)(2^m−1): count y per x=0 and per x≠0. The perpendicular quotient by a singular line has the split form with m−1 pairs (extend the vector to a hyperbolic pair and use the elementary hyperbolic basis reduction). Counting lines inside a maximal totally singular subspace thus multiplies by 2^{m−1}+1 per step; base m=0 equals 1. Gives 2∏_{i=1}^{m−1}(2^i+1).

At n=3 over F2 compare W=<111> (a=3,r=1, block size3: 30 projections, 240 lifts), W=<110,011> (a=3,r=2, three distinct active columns: 8 projections, 512 lifts), and W=<110,001> (a=3,r=2, sizes2,1: 12 projections, 768 lifts). The latter two have the same index 32 but different exact stabilizer counts. Thus active support plus rank prices the orbit, but named projective column geometry prices the actual equality family.

## Archive intersections

- [Common projected Lagrangian nullity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-projected-space-symmetric-nullity-continuation-weight.md): relative symmetric graph lifts determine intersection. Here many simultaneous local forms first impose projective blocks, then each permits a whole Lagrangian family. The central lift multiplicity is from a different, ordinary linear complement space.
- [Coset tree packet locks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/coset-tree-packet-locks-tournament-simplex.md): named packet incidence, not just a global sign count, partitions the allowed flips. Here identical normalized column labels are exactly the blocks of a joint diagonal algebra.
- [Cyclic seam clock integral norm](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-seam-clock-norm-and-averaging-denominator.md): retained operator yields splitting information lost by spectral counts. Generic linear combination and joint eigenprojectors make this precise here; finite-field generic choice is an argument over an extension, not an algorithm selecting an object in an unordered structure.
- [Peer binary/odd Pfaffian minimum support](https://app.slack.com/archives/C0CR5PHT4LR/p1798004393569779): split quadratic blocks govern an exact distribution rather than just rank. Our p=2 square condition changes Lagrangian counting even when the alternating ranks agree.

## Finite controls

Enumerated every W⊆F_p^n and U⊆F_p^{2n} by reduced row echelon form. Independently tested the basis pairings and, in characteristic two, quadratic values on basis vectors (polar vanish makes this sufficient). All 55,805 pairs tested; maximum projected dimension and count exactly matched.
p,n | W count | U count | pairs
---|---:|---:|---:
2,1 | 2 | 5 | 10
2,2 | 5 | 67 | 335
2,3 | 16 | 2825 | 45200
3,1 | 2 | 6 | 12
3,2 | 6 | 212 | 1272
5,1 | 2 | 8 | 16
5,2 | 8 | 1120 | 8960

Algorithm:
```js
function subspaces(p,d){
  const out=[];
  function choose(s,k){
    const slots=[];
    for(let i=0;i<s.length;i++)for(let j=s[i]+1;j<d;j++)
      if(!s.includes(j))slots.push([i,j]);
    const R=s.map(i=>Array.from({length:d},(_,j)=>+(i===j)));
    function fill(z){
      if(z===slots.length){out.push(R.map(x=>x.slice()));return}
      const [i,j]=slots[z];
      for(let a=0;a<p;a++){R[i][j]=a;fill(z+1)}
    }
    fill(0);for(let j=k;j<d;j++)choose([...s,j],j+1);
  }
  choose([],0);return out;
}
for(const [p,n] of [[2,1],[2,2],[2,3],[3,1],[3,2],[5,1],[5,2]]){
  const ws=subspaces(p,n),us=subspaces(p,2*n);
  for(const W of ws){
    let a=0,blocks={};
    for(let i=0;i<n;i++){
      const c=W.map(w=>w[i]);if(c.every(x=>!x))continue;
      a++;const f=c.find(x=>x);let inv=1;
      while(f*inv%p!==1)inv++;
      const k=c.map(x=>x*inv%p).join(',');
      blocks[k]=(blocks[k]||0)+1;
    }
    let want=1;
    for(let m of Object.values(blocks)){
      if(p===2){want*=2;for(let i=1;i<m;i++)want*=2**i+1}
      else for(let i=1;i<=m;i++)want*=p**i+1;
    }
    let dim=-1,num=0;
    for(const U of us){
      if(U.length<dim)continue;
      let ok=true;
      for(const w of W)for(const u of U){
        if(p===2&&u.slice(0,n).reduce((s,x,i)=>s+w[i]*x*u[n+i],0)%2)ok=false;
        for(const v of U){
          let val=0;
          for(let i=0;i<n;i++)val+=w[i]*(u[i]*v[n+i]-v[i]*u[n+i]);
          if(val%p)ok=false;
        }
      }
      if(ok){if(U.length>dim){dim=U.length;num=0}num++}
    }
    if(dim!==2*n-a||num!==want)throw Error('mismatch');
  }
}
```

Open: characterize when the actual grid's face relation quotient contains such independent plane blocks. The direct product lower bound is stronger than a crude obstacle estimate only under the independent local group hypotheses; no transfer to the source's choiceless lower bound, halting problem, or ordinary automorphism tower.
