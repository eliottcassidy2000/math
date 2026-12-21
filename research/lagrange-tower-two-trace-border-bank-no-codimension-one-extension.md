# The exact rank-five bank cannot be extended by any sixth slice

The [two-trace-border construction](https://github.com/eliottcassidy2000/math/blob/41bbae7e89b1a3eb8d969a1a78a58a5ba6ba9121/research/erdos-automorphism-tower-two-border-seven-probes.md) supplies a complete rank-five seven-probe bank. It is **not** a seed for a rank-six witness: there is no sixth matrix at all, even an arbitrary asymmetric one, which extends it with its seam. This is a restriction on the *whole old bank*, not just on proposed new matrices having a particular field formula. Combined with the [independent leg-symmetry exclusion](https://github.com/eliottcassidy2000/math/blob/848ed2e0c086ab254dff2dda4d322026b969fbde/research/hadamard-tower-rank-six-three-leg-degree-obstruction.md), it directs the remaining search toward a genuinely different asymmetric bank. Existence in that unrestricted case is open.

## General exact extension test

Treat the old matrices, including the seam \(J\), as a six-dimensional binary space \(W\) in \(\operatorname{End}(\mathbb F_2^7)\); all its nonzero members except \(J\) are invertible. A new matrix \(D\) works exactly when
\[
 Dx\notin W x \qquad\text{for every }x\ne0.
\]
This is simply the assertion that \(D+M\) is injective for every \(M\in W\). At \(Jx\ne0\), evaluation \(M\mapsto Mx\) on \(W\) has no kernel, so \(Wx\) is a hyperplane. If \(L_x\) is its nonzero annihilator, the condition is the **linear equation** \(L_x(Dx)=1\) in the 49 unknown entries of \(D\). At \(Jx=0\) the kernel is exactly the seam line, so the condition is a disjunction of two linear nonzero reads. Thus the outside hyperplane equations can be exhausted before the disjunctions are even touched. An odd dependency among their \(x\otimes L_x\) gives a short, exact obstruction.

## A seven-receipt obstruction valid for the whole two-border family

In the published bank write \(K=\mathbb F_{2^m}\) (here \(m=5\)) and \(\beta\ne0\) for the coefficient of the border input from which the seam gets its value. Fix that border input to 1 and all other border inputs to 0. Call its vector \(b\), and take \(x=(a,b)\), \(a\in K\). Then \(Jx\ne0\) and every old matrix has field output
\[
 va+\sqrt v\,\beta .
\]
For \(a\ne0\) the nonzero field functional
\[
 L_a(y,\text{border})=\operatorname{Tr}\!\left(\frac{a}{\beta^2}y\right)
\]
annihilates every evaluation at \(x\), including the seam. Indeed \(\operatorname{Tr}(z\sqrt v)=\operatorname{Tr}(z^2v)\); the two field terms therefore cancel. Since \(Wx\) is a hyperplane, this is its unique nonzero annihilator. The condition on an arbitrary added slice becomes
\[
 \operatorname{Tr}\!\left(\frac{a}{\beta^2}\operatorname{pr}_K D(a,b)\right)=1\qquad(a\ne0).
\]
The left side is a Boolean polynomial of degree at most two in the bits of \(a\), because \(D(a,b)\) is affine-linear in \(a\). Its value at zero is zero. Summing over any three-dimensional binary subspace of \(K\) gives zero on the left and seven ones on the right. This is a seven-row dependency composed entirely of outside-seam equations. The proof applies unchanged to any published trace-border width at least two and field rank \(m\ge3\) when the old subspace has codimension one in the prospective maximum bank (the rank-seven width-two case is the stated application).

In the pinned coefficients \(K=\mathbb F_2[t]/(t^5+t^2+1)\), \(\beta=t\), take the binary span of \(1,t,t^2\). With input coding \(x=a+32b_1+64b_2\), the seven \((x,L_x)\) masks are
\[
 (65,4),(66,18),(67,22),(68,9),(69,13),(70,27),(71,31).
\]
Direct binary elimination of all 64 outside-seam equations gives coefficient rank 32 and finds this dependency. Rank 32 is not needed for the proof.

## A cyclic microcosm for small-rank tests

As a check independent of the rank-six kernel-degree argument, I enumerated all \(2^{24}\) cyclic ternary tensors with three binary four-dimensional legs. Not one has rank-three contractions at all 15 nonzero parameters, even *without* the border equations. There are 744 passing the first 14 contractions and zero passing the fifteenth, in this order:
\[
1,2,4,8,3,5,6,9,10,12,7,11,13,14,15 .
\]
The enumeration uses one bit per orbit of \((i,j,k)\mapsto(j,k,i)\), and XOR-updates the sixteen contraction matrices in binary Gray order. This four-dimensional census is a microcosm, not the argument excluding rank-six cyclic symmetry.

```js
const N=4, U=15, ids=Array.from({length:64},(_,s)=>{
  const i=s>>4,j=(s>>2)&3,k=s&3;
  return Math.min(s,16*j+4*k+i,16*k+4*i+j);
});
const keys=[...new Set(ids)];
const d=keys.map(k=>Array.from({length:16},(_,x)=>{
  let A=0;
  for(let i=0;i<4;i++) if(x>>i&1)
    for(let j=0;j<4;j++) for(let l=0;l<4;l++)
      if(ids[16*i+4*j+l]===k) A^=1<<(4*j+l);
  return A;
}));
const R=new Uint8Array(65536);
for(let A=0;A<R.length;A++){
  const b=[0,0,0,0];
  for(let i=0;i<4;i++){
    let a=(A>>(4*i))&15;
    while(a){
      const j=31-Math.clz32(a);
      if(b[j]) a^=b[j]; else {b[j]=a;R[A]++;break;}
    }
  }
}
const A=new Uint16Array(16), X=[1,2,4,8,3,5,6,9,10,12,7,11,13,14,15];
const seen=new Uint32Array(15);
for(let s=1;s<2**keys.length;s++){
  const u=d[31-Math.clz32(s&-s)];
  for(let x=1;x<=U;x++) A[x]^=u[x];
  for(let j=0;j<X.length&&R[A[X[j]]]===3;j++) seen[j]++;
}
if(keys.length!==24 || seen[13]!==744 || seen[14]!==0) throw Error("census");
```
