# Two mixed returns detect a circuit that all proper named subbanks miss

This combines the [transvection circuit](https://github.com/eliottcassidy2000/math/blob/74363d69620ec79a5ca973ecf1416e19e6759154/research/ramanujan_grassmann_duality_arbitrary_arity_transvection_circuit_20261214.md) with the [modular norm-rank read](https://github.com/eliottcassidy2000/math/blob/f92e8324881fae6f5b6e227d76c78d3f08d13f3e/research/grassmann_dual_common_image_modular_norm_rank_20261214.md). On the complementary **point and hyperplane** charts of the \(m\)-circuit, every proper coordinate subbank still agrees. But on *any* two-dimensional coefficient subspace whose support uses all \(m\) coordinates, the hyperplane norm ranks higher by exactly **\(q^{m-1}\)**. A single return cannot distinguish. For odd \(m\) over \(\mathbf F_2\), the norm of the entire bank instead vanishes on both charts. Thus a smaller mixed read can recover a mark lost by the largest norm. This is a finite marked-frame result, not a claim about unframed arithmetic Frobenius or an absolute shtuka.

## Marked subgroup and the rank formula

Use the \(2m\)-dimensional circuit with image vectors \(u_1,\ldots,u_{m-1}\) independent, \(u_m=\sum_{i<m}u_i\), and independent \(\phi_i\) all annihilating the image space. The marked element for coefficient \(x\in\mathbf F_q^m\) is \(g_x=I+\sum_i x_i u_i\phi_i\). These multiply additively and the coefficient map is faithful. Let \(H\subseteq\mathbf F_q^m\) be an \(r\)-dimensional linear subspace, \(r>0\), and \(N_H=\sum_{x\in H}P_{g_x}\) on each permutation module in coefficient characteristic \(p\mid q\). An orbit contributes rank one exactly when it is free: the orbit sum is multiplied by the stabilizer order, zero for a nontrivial \(p\)-subgroup. Let \(W_m(H)\) be the number of vectors of \(H\) with every coordinate nonzero. Let \(M_H\) be the rank-\(r\) column matroid of a generator matrix for \(H\); loops are allowed. Then
\[
\operatorname{rank}N_H(\mathrm{hyperplanes})-\operatorname{rank}N_H(\mathrm{points})
=\frac{q^{m-r}}{q-1}\left(W_m(H)+(q-1)\chi_{M_H}(0)\right).
\]

**Points.** For a line represented by \(v\), put \(b_i=\phi_i(v)\). A unipotent can preserve a line only by fixing its vectors. If \(S=\operatorname{supp}b\ne[m]\), the image vectors on \(S\) are independent. The stabilizer inside \(H\) is therefore \(H\cap \mathbf F_q^{S^c}\), where the latter denotes vectors supported on \(S^c\); it is zero precisely when projection onto \(S\) is injective. This is the spanning-set test in \(M_H\). For full support, unrestricted coefficients that stabilize the line form one line with full-support generator \((1/b_1,\ldots,1/b_{m-1},-1/b_m)\). Inverting coordinates and changing the last sign is a bijection on full-support tuples, so exactly \(W_m(H)\) full-support \(b\)'s must be removed from the naive projection count. Each \(b\) has \(q^m\) lifts \(v\); divide nonzero lifts by \(q-1\) and free points by \(q^r\). The zero vector is never counted because \(r>0\).

**Hyperplanes.** Represent a hyperplane by a covector line \([\alpha]\), and put \(a_i=\alpha(u_i)\). Its stabilizer has coefficients zero on \(\operatorname{supp}a\) because the \(\phi_i\) are independent. Here the tuple \(a\) satisfies \(a_m=\sum_{i<m}a_i\), and has \(q^{m+1}\) lifts. The number of tuples on a prescribed support of size \(s\) is \(((q-1)^s+(q-1)(-1)^s)/q\): after changing the last sign this counts nonzero entries summing to zero, by the elementary recurrence \(A_0=1,\ A_s=(q-1)^{s-1}-A_{s-1}\). Again divide by \(q-1\) and by \(q^r\). Cancel the common \((q-1)^s\) terms against the point formula. The remaining signed sum runs over all spanning subsets of the column matroid and equals \(\chi_{M_H}(0)\) by the subset expansion of the characteristic polynomial. This proves the formula, including loops (where the signed sum cancels and no full-support word exists).

## Read budgets and the large-norm failure

If a two-dimensional \(H\) has full support, let \(t\) be its number of distinct projective column directions. There are \(t\) forbidden kernel lines for a full-support word, so \(W_m(H)=(q-1)(q+1-t)\). The signed spanning sum is \(t-1\): the signed sum over all subsets is zero; the empty subset contributes one, and nonempty subsets on each one of the \(t\) single directions have signed sum \(-1\). Substitution leaves gap \(q^{m-1}\), independently of \(t\). Choose, for example, the span of the first coefficient vector and the sum of all the others. This uses just two mixed generators over a prime field; for nonprime \(q\) the norm uses their full \(\mathbf F_q\)-span, not only two cyclic \(p\)-subgroups. A one-dimensional coefficient bank agrees, as do all coordinate-proper banks. The former also follows directly from the formula: with no loops the signed spanning sum is \(-1\) and \(W_m=q-1\).

For the full bank the point norm has rank zero (the image span has dimension \(m-1\)), and the hyperplane rank is \((q-1)^{m-1}+(-1)^m\). At \(q=2\), every odd \(m\ge3\) gives zero for both, while the two-mixed-return rank gap is \(2^{m-1}\). For \(m=3\), use the first generator and the product of the second and third; their norm ranks are **4 and 8**, although the rank of the full three-return norm is zero on both sides. This distinguishes two notions of arity: how many of the *named* coordinates an observer touches, and how many *mixed* elements it is allowed to apply. There is no conflict with the general [transitive Artin construction with a true mixed-arity lower bound](https://github.com/eliottcassidy2000/math/blob/6f3fd547542ab23948959e170d3d1ee783af0f11/research/fermat_artin_transitive_unbounded_synchronous_arity_burnside_20261214.md), which uses different carriers.

## Archive reads and replay

[Hidden interaction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) says proper faces may all agree. [Ramified Frobenius](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md) distinguishes separate reconstructions from jointly marked reads. [Exact versus noisy trace](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) suggests keeping the actual observable before comparing budgets: a common fixed count and a modular free-orbit rank are not interchangeable.

The replay checks all 3,282 nonzero binary coefficient subspaces for \(2\le m\le6\) by the two stabilizer tests, including the full-bank and rank-two formulas.

```js
console.log((() => {

const pop=x=>x.toString(2).replace(/0/g,"").length;
let spaces=0;
for(let m=2;m<=6;m++){
 const Q=1<<m, U=Q-1, A=(1<<(m-1))-1;
 const banks=new Map([["0",[0]]]), queue=[[0]];
 for(let z=0;z<queue.length;z++){
  const s=queue[z];
  for(let x=1;x<Q;x++)if(!s.includes(x)){
   const b=s.concat(s.map(y=>x^y)).sort((a,c)=>a-c), key=b.join(",");
   if(!banks.has(key)){banks.set(key,b);queue.push(b);}
  }
 }
 for(const W of queue.slice(1)){
  let lo=0,hi=0,mu=0;
  for(let b=0;b<Q;b++){
   // N_x b: first m-1 coordinates after eliminating u_m=sum u_i.
   if(W.slice(1).every(x=>((x&b&A)^((x&b&(1<<(m-1)))?A:0))!==0))lo+=Q;
   if(pop(b)%2===0&&W.slice(1).every(x=>(x&b)!==0))hi+=2*Q;
   if(W.slice(1).every(x=>(x&b)!==0))mu+=pop(b)%2?-1:1;
  }
  const delta=Q/W.length*(mu+Number(W.includes(U)));
  if((hi-lo)/W.length!==delta)throw Error("gap");
  const sup=W.reduce((x,y)=>x|y,0);
  if(W.length===4&&delta!==(sup===U?Q/2:0))throw Error("rank two");
  if(W.length===Q&&(lo!==0||hi/W.length!==(m%2?0:2)))throw Error("full");
  spaces++;
 }
}
return spaces;
})());
```
