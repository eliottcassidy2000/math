# Residual isometry orbits for a negative two-cycle of toric descent

2026-12-10. The [nonsplit toric comparison model](https://github.com/eliottcassidy2000/math/commit/56f13088dd031946cc9d5f938d896292a1befefc/05-knowledge/results/fermat_nonsplit_toric_unramified_recovery_horizon_20261210.md) gives an arithmetic unit label before the remaining integral isometries act. For the rank-two negative signed cycle there is a closed orbit count after that action. When the residue size is \(-1\) modulo the coefficient prime, the count distinguishes whether \(-1\) splits at that prime, even though the raw arithmetic label groups are identical. This is a local marked toric calculation, not a global realization or an absolute shtuka.

## The label space and the residual action

Take odd coefficient prime \(p\), residue size \(Q\) prime to \(p\), and fix the descent generator and monodromy form. In rank two let
\[
 G=\begin{pmatrix}0&-1\\1&0\end{pmatrix}.
\]
Any invariant nonsingular symmetric monodromy form is a nonzero scalar multiple of \(I_2\) (apply \(GNG^t=N\) entry by entry). The arithmetic label module in this model is the cokernel of \(X\mapsto QGXG^t-X\) on symmetric matrices over \(\mathbb Z_p\). Decompose symmetric matrices as
\[
 z_0 I_2+
 x\begin{pmatrix}1&0\\0&-1\end{pmatrix}
 + y\begin{pmatrix}0&1\\1&0\end{pmatrix}.
\]
The scalar line has eigenvalue \(+1\) under conjugation by \(G\), the traceless plane eigenvalue \(-1\). Consequently if \(p\mid Q-1\) the label module is scalar of size \(p^{v_p(Q-1)}\), with trivial isometry action. If neither \(Q-1\) nor \(Q+1\) is divisible by \(p\), there is just the zero label. The nontrivial orbit problem is \(p\mid Q+1\): put \(t=v_p(Q+1)\), so the arithmetic label is \((x,y)\in(\mathbb Z/p^t)^2\).

An integral isometry commuting with the **fixed** descent generator is \(aI+bG\) with \(a^2+b^2=1\). Indeed the matrix centralizer is the linear span of \(I,G\), and preserving a nonzero scalar monodromy is exactly the indicated norm equation. Identify the traceless plane with \(\mathbb Z_p[i]\) by \(x+iy\). Direct conjugation sends \(x+iy\) to \((a+ib)^2(x+iy)\) (using inverse conjugation instead gives the same orbits). Thus the acting group is the square subgroup of the norm-one units. Modulo \(p^k\) all norm-one units lift: in the split case use the pair \((u,u^{-1})\); in the inert case lift any unit and divide it by the square root of its norm in \(1+p^k\mathbb Z_p\). We do not permit arbitrary normalizers which replace the labeled descent generator by its inverse.

## Two orbit formulas

If \(p\equiv3\pmod4\), \(\mathbb Z_p[i]\) is unramified quadratic. Each nonzero element modulo \(p^t\) is \(p^{t-k}\) times a unit modulo \(p^k\), for unique \(1\le k\le t\). There are \((p^2-1)p^{2(k-1)}\) unit labels in this stratum. The square norm-one subgroup has size \((p+1)p^{k-1}/2\) and acts freely on them. Equivalently each possible unit norm gives two angular classes, since the norm-one fiber is a torsor for an index-two enlargement of the acting group. Including zero gives
\[
 \boxed{\ 2p^t-1\ }\qquad(p\equiv3\pmod4).
\]

If \(p\equiv1\pmod4\), split \(\mathbb Z_p[i]\) as \(\mathbb Z_p\times\mathbb Z_p\). Each coordinate is either zero or \(p^{t-k_i}\) times a unit, with \(k_i=0\) denoting zero. The square action is \((x,y)\mapsto(u^2x,u^{-2}y)\). At fixed \((k_1,k_2)\ne(0,0)\) the effective group has order \(\varphi(p^{\max(k_1,k_2)})/2\) and acts freely, since the larger coordinate sees every unit modulo that precision. There are \(\varphi(p^{k_1})\varphi(p^{k_2})\) labels there (convention \(\varphi(1)=1\)), so there are \(2\varphi(p^{\min(k_1,k_2)})\) orbits. One can read the two factors as the square class of the normalized unit in the more precise coordinate and the product of the two normalized units modulo the less precise coordinate's modulus (omit the latter for a zero coordinate). Summing over all strata yields
\[
 \boxed{\ 2p^t-1+\frac{4(p^t-1)}{p-1}\ }\qquad(p\equiv1\pmod4).
\]
Indeed the sum of \(\varphi(p^{\min(k_1,k_2)})\) over \(0\le k_1,k_2\le t\) is \(p^t+2\sum_{j=0}^{t-1}p^j\), by telescoping; then count the zero orbit only once.

For example, at \(p=3,Q=2\) there are five residual orbits of the nine raw labels. At \(p=5,Q=9\) there are thirteen of the 25 raw labels. These are orbit counts for this fixed integral monodromy and descent, not assertions about which higher-rank split periods come from global varieties.

## Residue enumeration

The replay enumerates all norm-one pairs, applies their squares to all labels, and checks the orbit formulas. For \(p=3\) at precisions 1, 2, 3 the counts are \(5,17,53\); for \(p=5\) they are \(13,73,373\).

~~~js
function orbits(p,t){
 const q=p**t,mod=x=>(x%q+q)%q,act=new Map();
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)if(mod(a*a+b*b)===1){
  const x=mod(a*a-b*b),y=mod(2*a*b);act.set(x*q+y,[x,y]);
 }
 const seen=new Uint8Array(q*q);let ct=0;
 for(let x=0;x<q;x++)for(let y=0;y<q;y++)if(!seen[x*q+y]){
  ct++;
  for(const [a,b] of act.values())seen[mod(a*x-b*y)*q+mod(b*x+a*y)]=1;
 }
 const expected=2*q-1+(p%4===1?4*(q-1)/(p-1):0);
 if(ct!==expected)throw Error([p,t,ct,expected]);return ct;
}
for(const p of [3,5,7,13])for(let t=1;t<=(p<8?3:2);t++)console.log(p,t,orbits(p,t));
~~~
