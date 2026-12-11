# Exact space–iteration exchange for two level-11 Frobenius palettes

**Proved in the finite additive-color gauge model.** At F₃₁ the two isogenous curves 11.a3 and 11.a2 have the same Frobenius polynomial. On palettes E[5^m], the minimum number of vertices that distinguishes their unpointed fixed-state counts at return F^k is exact. If b=v₅(k)<m−1, it is 5^(m−1−b); if b=m−1, it is 3; if b≥m, there is no separation. This is a finite coefficient test for the [cross-field tournament dictionary](cauchy_a000568_cross_field_dictionary_20261211.md), not an ordinary A000568 invariant or an absolute shtuka.

The coefficient groups and Frobenius matrices are those of [Riemann's level-11 torsion tower](riemann_level11_paley_collision_triangle_torsion_tower_20261211.md). The gauge model is [Littlewood's additive color construction](littlewood_p_color_tournament_pants_frobenius_20261211.md). Background research supplied the odd-cycle argument and the first level-25 calculation; the p-primary lattice argument below gives the all-size lower bound, including permutations with mixed cycle lengths and no fixed root.

## 1. The cycle lattice of an odd-primary vertex permutation

Write L_n=H₁(K_n;ℤ) for the graph cycle lattice. Giving skew-symmetric edge colors in a finite abelian group A and identifying vertex-origin changes gives Hom(L_n,A). Indeed the boundary image on vertices consists of the integral degree-zero vectors, a free direct summand; restriction of any edge cochain to L_n is onto and has precisely the origin changes as its kernel. The quotient by S_n afterwards is the **unpointed** colored model. A Frobenius action on A commutes with the vertex action.

Let τ be a permutation of p-power order for an odd prime p. Choose a vertex cycle of minimal length d₀, dividing all other vertex cycle lengths. If d₀>1, keep its directed polygon; if d₀=1, keep just its root vertex. For each other vertex cycle of length d, attach its d vertices by one leaf edge each to the corresponding root-cycle vertex modulo d₀. This is a τ-invariant connected graph B, with one cycle if d₀>1 and none otherwise.

Every non-B edge orbit has a coherent orientation, since the odd-order action cannot reverse an edge. For its representative choose a path in B between the endpoints, and subtract that path from the edge to obtain a circulation. The stabilizer of the edge fixes both endpoints and fixes the whole root polygon because its orbit length is a multiple of d₀. It therefore fixes the chosen path, including its leaf edges. Thus circulation lifts can be translated around the orbit consistently. Restricting a circulation to the non-B edges now gives a split integral exact sequence, with the lifts just constructed as a section. Hence as a τ-lattice,

    L_n = (one trivial ℤ if d₀>1) ⊕ ⊕_(non-base edge orbits O) ℤ[O].

Each O has size a p-power at most the longest τ vertex cycle (a pair of p-power periods has lcm equal to the larger). In particular, for an odd n-cycle τ, the base is the nearest-neighbor polygon and

    L_n ≅ ℤ ⊕ ℤ[C_n]^((n−3)/2).

This is a decomposition of the actual cycle lattice, not just its rank or its reduction modulo p. Under one twisted return τF on the odd n-cycle, the fixed count is

    |ker(F−1)| · |ker(F^n−1)|^((n−3)/2),

because a color on a free cycle is chosen at one site and must close after n steps.

## 2. Tame vertex permutations cannot shorten the space threshold

For an arbitrary σ, decompose σ=τs into commuting p-primary and prime-to-p parts. Work first on the cycle lattice L_n over ℤ_p. The averaging projector of s splits it as L^s⊕L'; over an algebraic closure of the residue field, s has no eigenvalue 1 on L'. If F is unipotent modulo p, so is the commuting product τF on the color cochains modulo p. On the s-complement, σF−1 is therefore invertible modulo p and modulo every p-power. Thus the fixed count comes only from Hom(L^s,A) with action τF.

For completeness, the lattice L^s is still a direct sum of transitive permutation modules for τ. Each such module on a cyclic orbit of length p^a has endomorphism ring ℤ_p[C_(p^a)], which is local: mod p it is the local ring F_p[t]/(t−1)^(p^a), and units lift by completeness. Let a decomposition L=N⊕N' be given and project an original first transitive summand M onto each complement. The two compositions back to M add to its identity; one is a unit. Its projection into the corresponding summand is a split copy of M and is a graph over the original M, so quotienting it out leaves the original complementary direct sum of transitive modules. Induct on their finite number. Apply this to the tame invariant summand and its complement. No larger orbit modules can appear.

Therefore every fixed count of **any** σ on n vertices depends only on the kernel sizes |ker(F^d−1)| for p-powers d≤n. This necessity is stronger than a one-cycle argument. It includes cases where one cannot choose a fixed root for σ itself.

Finally twisted Burnside gives the number of *orbits* fixed by F as 1/n! times the sum of these σ-twisted fixed counts: an F-stable orbit contributes exactly n! fixed pairs (color class before vertex quotient, relabeling). Thus equality of all per-permutation counts implies equality after forgetting labels.

## 3. The exact trade at E[5^m]

Riemann proves at p=31 that the Smith exponents of F^k−1 on the two 5-adic Tate lattices are (b,b+2) and (b+1,b+1), with b=v₅(k). Consequently the level-5^m kernel sizes differ precisely when b=m−1. Both underlying actions are unipotent modulo 5.

- For b<m−1, put n₀=5^(m−1−b). For n<n₀, all relevant p-power d have v₅(kd)<m−1; every term of twisted Burnside agrees by §2. At n=n₀ only a full n-cycle can have p-primary order n₀. Its single conjugacy class separates by §1; Riemann's two kernels at exponent kn₀ are 5^(2m−1) and 5^(2m). If H=(n₀−3)/2, the unpointed excess for 11.a2 over 11.a3 is exactly

      (5^(2b+2)/n₀) · [5^(2mH)−5^((2m−1)H)].

  The factor 1/n₀ is the conjugacy mass of the n-cycle. At E[25] and k=1, n₀=5; the difference is 2,500, with counts **2,036,625 and 2,039,125**. At E[125], the corresponding trade is 25 vertices at k=1, 5 vertices at k=5, or 3 at k=25. Sizes 6 through 24 at k=1 are ruled out by the module argument, not merely skipped by a census.
- If b=m−1, size three separates by the triangle formula: the charge is one copy of A modulo sign, and F^k+1 is invertible, so the difference is half the difference of fixed kernel sizes. Sizes one and two have no cycle charge.
- If b≥m, both F^k are identity on these palettes, so no vertex count distinguishes them by this return.

Equivalently, within this finite test vertex action can supply precisely the missing 5-adic cycle length. It cannot supply information about the absolute base, integral Hodge lines, or ordinary uncolored orientation counts. This maintains the distinction between [ordinary A000568](https://oeis.org/A000568/internal), the labeled orientation cube, and additive gauge classes with arithmetic coefficients. The result is a finite example for the absolute-shtuka discussion, not a realization of the dream.

## Archival transfers

- [March prime-polynomial Burnside decomposition](https://github.com/eliottcassidy2000/math/commit/3c3ca068c3f83d8feab08e987238479e6f664b8b): keep the full conjugacy type before averaging. Here the single maximal 5-power cycle supplies the first difference; ordinary orientation signs are not transferred.
- [July relation-lattice rate theorem](https://github.com/eliottcassidy2000/math/commit/f2f287073bf7833f1c3f3302146f96c8696e9608): name the actual relation lattice rather than extrapolate a scalar spectrum. Here the retract onto non-base edges is an integral module splitting.
- [October order-10 prime cycle-index ledger](https://github.com/eliottcassidy2000/math/commit/235333940cab42a6b4ef7126a742c7cf040e91b0): an exact marked inventory and its unmarked quotient are different layers. The tests below include mixed cycle type (10,2), so the lower bound is not inferred just from fixed-root cases.

The current prime-budget discussion likewise distinguishes fixed-depth local observability from a wider arithmetic object. Here there is a genuine all-finite-level identity because the lattice and the two Smith laws are exact. This does not transfer a prime tail or solve an open conjecture.

Next: for palettes not unipotent mod p, quantify the joint effect of the tame eigenvalues and τ modules rather than simply erasing the tame complement. Also ask which finite gluing invariants survive passage from one local prime to good-reduction families; do not infer the absolute-shtuka statement from these return counts.

## Exact replay

Root-normalized integer matrices, elimination by 5-adic unit pivots, and class weights. The five-vertex counts are computed, not inserted. The mixed tame/wild cases supplement the proof, rather than replacing the all-size argument.

```js

function replay(){
 const ck=(x,msg)=>{if(!x)throw Error(msg)};
 const mod=(x,p)=>(x%p+p)%p;
 const C=[[0,-31],[1,7]],D=[[1,-5],[5,6]];
 const fac=n=>{let f=1n;for(let i=2;i<=n;i++)f*=BigInt(i);return f;};
 function parts(n,max=n){
   if(n===0)return [[]];let a=[];
   for(let d=Math.min(n,max);d>=1;d--)for(const v of parts(n-d,d))a.push([d,...v]);
   return a;
 }
 function dconj(parts){const m={};let z=1n;for(const d of parts){m[d]=(m[d]??0)+1;z*=BigInt(d*m[d]);}return z;}
 function power(F,k,q){
   const mul=(A,B)=>A.map(r=>[mod(r[0]*B[0][0]+r[1]*B[1][0],q),mod(r[0]*B[0][1]+r[1]*B[1][1],q)]);
   let A=[[1,0],[0,1]];
   while(k){if(k%2)A=mul(A,F);F=mul(F,F);k=Math.floor(k/2);}
   return A;
 }
 function kernelExp(M,m){
   let q=5**m,s=0,N=M.length;
   for(;m>0 && s<N; m--,q/=5){
     while(s<N){
       let i=s,j=s;
       while(i<N){j=s;while(j<N&&M[i][j]%5===0)j++;if(j<N)break;i++;}
       if(i===N)break;
       [M[i],M[s]]=[M[s],M[i]];
       for(let k=0;k<N;k++)[M[k][j],M[k][s]]=[M[k][s],M[k][j]];
       let u=1;while(mod(u*M[s][s],q)!==1)u++;
       for(let d=s;d<N;d++)M[s][d]=mod(u*M[s][d],q);
       for(let k=s+1;k<N;k++){
         const c=M[k][s];
         if(c)for(let d=s;d<N;d++)M[k][d]=mod(M[k][d]-c*M[s][d],q);
       }
       s++;
     }
     if(!M._exp)M._exp=0;
     M._exp+=N-s;
     for(let i=s;i<N;i++)for(let j=s;j<N;j++)M[i][j]/=5;
   }
   return M._exp??0;
 }
 function fixed(parts,F,m,k){
   const n=parts.reduce((x,y)=>x+y,0),r=n-1,inv=[],edges=[],idx=new Map,q=5**m;
   let p=0;
   for(const d of parts){for(let i=0;i<d;i++)inv[p+i]=p+(i+d-1)%d;p+=d;}
   for(let i=0;i<r;i++)for(let j=i+1;j<r;j++){idx.set(i*n+j,edges.length);edges.push([i,j]);}
   F=power(F,k,q);
   const N=2*edges.length,M=Array.from({length:N},()=>Array(N).fill(0));
   for(let a=0;a<edges.length;a++){
     const [i,j]=edges[a];
     for(let [u,v] of [[r,i],[i,j],[j,r]]){
       u=inv[u];v=inv[v];if(u===r||v===r)continue;
       const sign=u<v?1:-1,b=idx.get(Math.min(u,v)*n+Math.max(u,v));
       for(let s=0;s<2;s++)for(let t=0;t<2;t++)M[2*a+s][2*b+t]+=sign*F[s][t];
     }
   }
   for(let i=0;i<N;i++){M[i][i]--;for(let j=0;j<N;j++)M[i][j]=mod(M[i][j],q);}
   return kernelExp(M,m);
 }
 const counts=[]; let checks=0;
 for(let n=1;n<=5;n++){
  const a=[];for(const M of [C,D]){
   let s=0n;for(const l of parts(n)){s+=(fac(n)/dconj(l))*(5n**BigInt(fixed(l,M,2,1)));checks++;}
   ck(s%fac(n)===0n,'Burnside integer');a.push(String(s/fac(n)));
  }counts.push(a);
 }
 ck(JSON.stringify(counts)===JSON.stringify([['1','1'],['1','1'],['13','13'],['675','675'],['2036625','2039125']]),'level 25');
 const mixed=[];for(const T of [[5,1],[5,5],[10],[10,2],[5,5,5]]){
  const p=fixed(T,C,3,1),q=fixed(T,D,3,1);ck(p===q,'under threshold');checks+=2;mixed.push([T,p]);
 }
 for(const k of [1,5,25])for(const m of [2,3]){
  const E=[fixed([3],C,m,k),fixed([3],D,m,k)];
  ck((E[0]!==E[1])===(k===5**(m-1)),'triangle iteration');checks+=2;
 }
 return {counts,mixed,checks};
}

console.log(replay());
```
