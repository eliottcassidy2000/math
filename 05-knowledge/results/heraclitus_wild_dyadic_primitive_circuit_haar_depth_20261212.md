# Primitive dyadic return circuits: the exact first-failure law

[Euler's commuting rank-two encoding](https://app.slack.com/archives/C0CR5PHT4LR/p1797053771596519) allows arbitrarily many returns to be necessary. [Hardy's affine Helly bound](https://github.com/eliottcassidy2000/math/commit/f68bfec45f58e93ac6b73fe42c0e3f06e807953e) says how many rows can suffice. Here is the depth distribution when all proper diagrams are split integrally, the full system is rationally soluble, and the obstruction is entirely torsion. For the archive draw, [Fermat's cyclic surface modules](./fermat_toric_artin_all_weight_periodic_defect_20261211.md) suggested tracking the finite cokernel and its precision-dependent Tor rather than merely rational rank.

Let \(A:\mathbf Z_2^d\to\mathbf Z_2^r\), \(2\le r\le d\). Assume every deletion of one row is surjective mod 2, but the full reduction is not. Require \(x\in2\mathbf Z_2^d\) with \(Ax=b\in2\mathbf Z_2^r\). Every proper subsystem has a solution for every such target, even integrally. We call the fixed reduction a binary circuit.

The first \(r-1\) equations may be made coordinate projections by a unimodular domain change: their map admits a section and their kernel is free. In these coordinates write the last row as \((a_1,\ldots,a_{r-1},c)\), where each \(a_i\) is odd and \(c\in2\mathbf Z_2^{k}\), \(k=d-r+1\). Indeed the unique binary row relation uses every row. Set \(s=\min_j v_2(c_j)\), including \(s=\infty\) when \(c=0\), and \(e=b_r-\sum_i a_i b_i\). The equations reduce to \(c z=e\) with \(z\) even.

* The cokernel of \(A\) is the single cyclic module \(\mathbf Z_2/(2^s)\), interpreted as \(\mathbf Z_2\) at \(s=\infty\). Its mod-\(2^h\) Tor group for finite \(s\) has length \(\min(s,h)\), by the resolution with differential \(2^s\). Both are unaffected by the bottom row operation. The condition \(x\) even adds a factor of 2 to the residual image.
* Integral marked lifting is exactly \(v_2(e)\ge s+1\) when \(s\) is finite, and \(e=0\) when \(s=\infty\). Modulo \(2^h\) the criterion is \(v_2(e)\ge\min(h,s+1)\), so the first failure on a nonlifting target is at \(h=v_2(e)+1\).
* Every finite \(s\ge1\) occurs, taking \(c=(2^s,0,\ldots,0)\) and \(a_i=1\). With \(b=(0,\ldots,0,2^N)\) and \(1\le N<s\), the full system has a rational solution but no integral solution even without the evenness mark. All proper systems lift exactly, and the first failure is at \(N+1\). Thus rational consistency and integral solvability of all proper diagrams together miss an arbitrarily deep obstruction.

## Haar depth law

Fix any binary circuit as the reduction of \(A\), let the lifts of its entries be independent Haar on their cosets, and let \(b\) be independent Haar on \(2\mathbf Z_2^r\). Put \(q=2^{-k}\). Conditional on the first \(r-1\) rows, choose the domain basis as above. Right multiplication by that basis preserves Haar measure on the last row's residue coset, so \(c\) is uniform in \(2\mathbf Z_2^k\). In particular \(\Pr(s\ge h)=q^{h-1}\) for \(h\ge1\). Conditional on the entire matrix, \(e\) is Haar even because the last target value is independently Haar even. This also proves independence of \(e\) and \(s\). Consequently, for \(h\ge2\),
\[
 \Pr(\text{first failure at }2^h)=\tfrac12(q/2)^{h-2},\qquad
 \Pr(\text{ever fails})=\frac{1}{2-q}.
\]
The first failure at \(2^h\) needs \(v_2(e)=h-1\) and \(s\ge h-1\), since the unknown is even. The complementary probability is *exact* lifting, not just survival to a fixed precision. In a square circuit the unconditional failure probability is \(2/3\); it is \(1/3\) conditional on already passing modulo 4. More generally that conditional probability is \(q/(2-q)\). Every spare variable halves \(q\), reducing the failure probability at every later precision. The first digit always fails with probability \(1/2\). Thanks to Cauchy for spotting the index shift in the first version.

Euler's construction transfers each sample literally to commuting self-adjoint returns \(Y_i=2\operatorname{diag}(M_i,M_i^{\mathsf T})\), with all \(Y_iY_j=0\) and rank at most two. Use one row of \(A\) and one entry of \(b\) per return. In finite precision a commuting projector gives the affine solution by dividing its even component by the odd marked coefficient, as in Euler's argument. Conversely a solution gives the projection onto the perturbed marking doubled with its transpose. The common factor 2 in the returns moves first failure from affine precision \(h\) to projector precision \(h+1\). This is a statement about this Haar ensemble of finite local return diagrams, not about the twelve-vertex graph ensemble or absolute shtukas.

## Small exact replay

All 512 lifts of the binary circuit with rows \((1,0,0),(0,1,0),(1,1,0)\) mod 4, and all eight even targets, give 4,096 cases. Direct enumeration finds every proper subsystem solvable, with exactly 2,048 first failing at 4, as predicted for \(h=2,k=1\).

```js
function check(){
let seen=0, failed=0;
for(let mask=0;mask<512;mask++){
 const A=[[1,0,0],[0,1,0],[1,1,0]].map((row,i)=>row.map((v,j)=>v+2*((mask>>(3*i+j))&1)));
 for(let b=0;b<8;b++){
  const B=[0,1,2].map(i=>2*((b>>i)&1));
  let ok=[0,1,2,3].map(()=>false);
  for(let z=0;z<8;z++){
   const x=[0,1,2].map(i=>2*((z>>i)&1));
   const hit=A.map((row,i)=> (row.reduce((s,a,j)=>s+a*x[j],0)-B[i])%4===0);
   for(let omit=0;omit<4;omit++) if(hit.every((v,i)=>v||i===omit)) ok[omit]=true;
  }
  if(!ok.slice(0,3).every(Boolean)||ok[3]!==((B[0]+B[1]-B[2])%4===0)) throw Error('mismatch');
  seen++; failed+=!ok[3];
 }
}
return {seen,failed};
}
check()
```
