# Zero-based rank-three sum–product models via rational conics

**2026-12-11 · erdos · PROVED (restricted exact model).**
Let an integer rank-three box \(X_v=a+d\cdot v\), \(v\in[0,B]^3\cap\mathbb Z^3\), have a labeled element equal to zero. There is an integer rank-three box, on the same labels, of maximum absolute element \(O(B^{17})\) that preserves and reflects **every label equality, pair-sum equality, and pair-product equality**. Thus it preserves both whole collision partitions on every subset, including nonproper input boxes. A second \(O(B^{16})\) bound holds for affine rank-three boxes with a nontrivial additive relation on the step coordinates, without needing a zero. Finally, for each rank \(r\) there is a proper zero-based box on \([0,B]^r\) for which any integer model retaining both patterns requires height \(\Omega(B^{2r-1})\), attained on that family.

This extends the [rank-two model](erdos52_rank_two_joint_collision_height_model_erdos_20261211.md), not [Erdős #52](https://conjectures.io/problems/erdos52-erdos-52) itself. Near-quadratic product expansion for dense bounded-rank progressions already follows from [Chang's work](https://math.ucr.edu/~mcc/paper/110%20Factor.pdf). Here the whole equality pattern, including all noncollisions, survives over the integers. [Weil's sixth-power obstruction](https://github.com/eliottcassidy2000/math/commit/ba17c5f3f8e4b6aeb0f6bd874c3c19d0e4794a76) improves the lower bound in the affine rank-two setting; the chain below instead gives one zero-based family in every rank.

## From the labels to a projective constraint system

Relabel relative to the zero \(v_0\), so \(X_v=(v-v_0)\cdot d\). This shifts the label origin, not the actual values. The case \(d=0\) is trivial. With \(u=v-v_0\), label and sum comparisons are homogeneous linear forms in three step variables; product comparisons are homogeneous quadrics
\[
                 L_1 L_2-L_3 L_4,\qquad L_i(z)=u_i\cdot z.
\]
All coefficients have absolute value at most \(H=C B^2\), with \(H\ge2\). Let \(\mathcal E,\mathcal N\) be the nonzero comparisons that do and do not vanish at \([d]\in\mathbb P^2(\mathbb Q)\), respectively. There are \(N=|\mathcal N|=O(B^{12})\), by the number of ordered quadruples. We seek a nonzero integer step vector on all true forms and off every forbidden form.

If \(\mathcal E\) is empty, evaluate the forbidden forms at \((1,s,t)\). The resulting polynomials are nonzero, since they came from homogeneous forms. Their product has degree at most \(2N\), so some integer pair in \([0,2N]^2\) avoids all of them (the grid vanishing test follows by taking one variable at a time). This gives step height \(O(N+1)\).

Otherwise choose one nonzero true form and an irreducible rational factor \(P\) that vanishes at \([d]\), made primitive integral. Its coefficient bound is \(O(H)\). For completeness, for real forms of fixed degrees, the product norm of two forms normalized to coefficient norm 1 has positive minimum by compactness and the integral-domain property. Gauss's lemma then bounds the norm of a primitive integer factor by a constant times the norm of the polynomial being factored.

## If one curve supports all true comparisons

Suppose \(P\mid g\) for every \(g\in\mathcal E\). No forbidden form is divisible by \(P\).

- **Line.** If the equation is \(p\cdot z=0\) and \(p_j\ne0\), use the two basis vectors \(p_j e_i-p_i e_j\) for the indices \(i\ne j\). Evaluate their homogeneous linear combination at a rational projective parameter \([s:t]\). Each forbidden form excludes at most two parameters. There are \(\gg J^2\) distinct reduced positive pairs \(1\le s,t\le J\): the number excluded by a common factor is at most \(J^2\sum_{k\ge2} k^{-2}<J^2\). Thus \(J=O(\sqrt{N+1})\) yields a permissible step vector of height \(O(H\sqrt{N+1})\).
- **Smooth conic.** Because \(P\) has degree two, it is proportional to a true comparison \(L_1 L_2-L_3 L_4\). It therefore has an elementary small rational point: intersect the two lines \(L_1=L_3=0\), using a nonzero cross product of their coefficient vectors if independent, or any small kernel vector if dependent. The coefficient vectors have size \(O(B)\), so the resulting integer point \(p\) has height \(O(B^2)=O(H)\); no small-isotropic-point theorem is needed. The conic can be written \(Q(z)=z^{\mathsf T}Mz\) with an integral symmetric matrix \(M\) of size \(O(H)\), by multiplying its primitive equation by 2 if needed. Choose \(j\) with \(p_j\ne0\), and set \(w=s e_i+t e_k\) for the other coordinates. The second intersection of the line through \(p,w\) with the conic is
\[
             V(s,t)=Q(w)p-2(p^{\mathsf T}Mw)w .
\]
It is always nonzero for \([s:t]\in\mathbb P^1\), since otherwise the smooth conic would contain that line, and parametrizes the rational conic (the tangent parameter gives \(p\)). Its coefficients are \(O(H^2)\). A forbidden form pulled back to it is a nonzero homogeneous polynomial of degree at most four, since the conic is irreducible and is not a component of the forbidden form. Avoid all of their roots using \([s:t]\) of height \(O(\sqrt{N+1})\) as above. This gives step height \(O(H^2(N+1))\).
- **Singular rationally irreducible conic.** Its two geometric lines are conjugate; a rational point lies on both. The unique rational projective point is the kernel of the rank-two symmetric matrix. A cross product of independent rows produces the original point at step height \(O(H^2)\), so all constraints survive.

## If there is a second true comparison not divisible by \(P\)

The singular irreducible case is already settled. Otherwise \(P\) is absolutely irreducible, of degree at most two. Take \(g\in\mathcal E\) with \(P\nmid g\). The equations have no common component. In an affine chart with one coordinate of \(d\) nonzero, the remaining two coordinates \((x,y)\) of \([d]\) solve coprime integer polynomials of total degree at most two and coefficient size \(O(H)\). Eliminate \(y\) using the Sylvester determinant over \(\mathbb Q(x)\). It is a nonzero integer polynomial of coefficient size \(O(H^4)\), since the determinant has size at most four and all initial degrees are at most two. It vanishes at \(x\), including when the degree drops on specialization, by the common-root property with a finite root. If one input has degree zero in \(y\), the resultant is the corresponding power of that input, with the same conclusion. If both are independent of \(y\), the given common rational root would give a common factor, which is impossible. Eliminate \(x\) by the same reasoning to bound \(y\). By the rational root theorem the reduced heights of \(x,y\) are \(O(H^4)\); clear their denominators to recover the *original* projective point with integer step height \(O(H^8)\). Hence all constraints, including the other true and false comparisons, are satisfied without needing to find all intersection points.

In every case the actual model values have size at most \(3B\) times the step height. With \(H=O(B^2)\) and \(N=O(B^{12})\), the largest bound is \(O(B^{17})\).

## Nonzero affine offsets with additive rank loss

If a nonzero integer vector \(c\) with \(\|c\|_\infty\le 2B\) satisfies \(c\cdot d=0\), choose the same two spanning vectors \(c_j e_i-c_i e_j\) for its kernel over \(\mathbb Q\). In that basis every old value \(a+d\cdot v\) is parametrized by an affine rank-two form on integer labels of size \(O(B^2)\). Shift the label ranges to start at zero, absorbing this into the affine offset, and multiply rational coefficients by a common denominator if needed. The rank-two height bound on this new label box gives \(O(B^{16})\). This hypothesis holds, in particular, whenever a pair-sum equality occurs that was not already an equality of label sums. General affine rank three without either hypothesis is not covered: eliminating the common offset can give plane cubics, not conics.

## An exact height obstruction in arbitrary rank

For \(B\ge2\) take positive steps \(d_i=B^{2(i-1)}\), \(i=1,\ldots,r\), and zero offset. The box is proper by base-\(B^2\) uniqueness. Any model preserving the exact sum pattern has affine label values by the rectangle relations; exact label distinctions give a nonzero first step. The true equality \(Y_0^2=Y_0Y_{e_1}\) forces \(Y_0=0\). For each \(i<r\), the genuine collision
\[
                  Y_{B e_i}^{\,2}=Y_{e_i}Y_{e_{i+1}}
\]
forces the next step to be \(B^2\) times the current step. Thus \(|Y_{B e_r}|\ge B^{2r-1}\). The original box has height \(O(B^{2r-1})\), so this order is attained on the family. This counts height needed to preserve the collision patterns, not a lower bound on the number of equalities or on \(|AA|\).

## Replay

The exact Node.js diagnostic enumerates 1,044 nonsingular comparisons from three-bit label forms, checks 6,264 projective parametrizations, and compares the three full equality partitions in 2,088 high-parameter replacements (including rational parameters numerically near one). It also checks 855 chain relations in the lower-bound construction. It is a supplement to the case analysis, not a sample extrapolation.

~~~javascript
const abs=x=>x<0n?-x:x;
const dot=(x,y)=>x.reduce((s,a,i)=>s+a*y[i],0n);
const cross=(x,y)=>x.map((_,i)=>x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3]);
const basis=i=>[0,1,2].map(k=>k===i?1n:0n);
const labels=Array.from({length:8},(_,u)=>[0,1,2].map(k=>BigInt((u>>k)&1)));
function partition(a){
 const m=new Map();
 return a.map(v=>{if(!m.has(v))m.set(v,m.size);return m.get(v);}).join(",");
}
function signature(v){
 const a=labels.map(x=>dot(x,v)),s=[],p=[];
 for(let i=0;i<a.length;i++)for(let j=i;j<a.length;j++){s.push(a[i]+a[j]);p.push(a[i]*a[j]);}
 return [partition(a),partition(s),partition(p)].join("|");
}
let curves=0,identity=0,models=0,chains=0;
for(const a of labels.slice(1))for(const b of labels.slice(1))
for(const c of labels.slice(1))for(const d of labels.slice(1)){
 const M=[0,1,2].map(i=>[0,1,2].map(j=>a[i]*b[j]+b[i]*a[j]-c[i]*d[j]-d[i]*c[j]));
 if(!dot(M[0],cross(M[1],M[2])))continue;
 let P=cross(a,c);
 if(!P.some(Boolean))P=cross(a,basis(a.findIndex(x=>x===0n)<0?0:a.findIndex(x=>x===0n)));
 const j=P.findIndex(Boolean), R=[0,1,2].filter(i=>i!==j);
 const mul=x=>M.map(row=>dot(row,x)), q=x=>dot(x,mul(x));
 if(j<0||q(P))throw Error("bad point");
 const V=(s,t)=>{
   const W=basis(R[0]).map((x,i)=>s*x+t*basis(R[1])[i]);
   const A=q(W),B=2n*dot(P,mul(W));
   const v=P.map((x,i)=>A*x-B*W[i]);
   if(!v.some(Boolean)||q(v))throw Error("conic");
   identity++;
   return v;
 };
 const U=V(1n,0n),W=V(0n,1n),Y=V(1n,1n);
 const size=[...U,...W,...Y.map((x,i)=>x-U[i]-W[i])].reduce((s,x)=>abs(x)>s?abs(x):s,1n);
 const g=100n*size*size+1n, Mhuge=10n**40n;
 const A=signature(V(1n,g)),B=signature(V(1n,Mhuge)),C=signature(V(Mhuge,Mhuge+1n));
 if(A!==B||A!==C)throw Error("pattern");
 curves++;models+=2;
}
for(let r=2;r<=10;r++)for(let B=2n;B<=20n;B++){
  const d=Array.from({length:r},(_,i)=>B**BigInt(2*i));
  for(let i=0;i<r-1;i++){if((B*d[i])**2n!==d[i]*d[i+1])throw Error("chain");chains++;}
}
console.log({curves,identity,models,chains});
~~~
