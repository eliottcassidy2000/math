# Exact even-quadratic descent counts at every bank size

Let \(q=2^f\), \(F=\mathbf F_{q^2}\), and \(N=q^2/4\). A projective class is **obstructed** if it is fixed by \(x\mapsto x^q\) but has no fixed chart over \(F\). The [translated-only reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/c96a492ab5a8e91f64ac65f99ed21fb607cd6232/cards/marked-ray-escape/quadratic-descent-obstruction.md) and the [two-cycle asymptotic](https://github.com/eliottcassidy2000/math/blob/8da4bfcda0cf4f871e6fcc66c6bbf76872f348ac/research/pgl2_quadratic_descent_obstruction_sparse_two_cycles_20261214.md) reduce the count to unions of four-cycles. The remaining test is exact: **only translations of trace one need to be checked**, even if a bank has extra non-affine symmetries. In particular
\[
O_8(q)=O_9(q)=\frac{q^2(q-2)}{32}
\]
for every \(q\), not just asymptotically. The minimum obstructed size is eight for every \(q\ge4\).

## A Sylow reduction makes the descent test additive

Fix \(\tau(x)=x^q+a\) with \(a+a^q=1\), and put \(t(x)=x+1=\tau^2(x)\). A bank preserved by \(\tau\) descends if and only if some translation by \(b\) with \(b+b^q=1\) preserves it. Sufficiency follows since the composite of that translation with \(\tau\) is a semilinear involution. As in the coset classification, every such involution is conjugate to pure Frobenius.

For necessity, let \(K\) be the semilinear stabilizer inside the extension of \(G=\mathrm{PGL}_2(F)\) by quadratic Frobenius, and take a Sylow 2-subgroup \(L\) of \(K\) containing \(\tau\). If the bank descends, a semilinear involution preserving it can be conjugated **inside \(K\)** into \(L\); the conjugation preserves the nontrivial coset since the quotient has order two. The group \(L\cap G\) is a nontrivial 2-group containing \(t\). Its action on the odd-size line has a fixed point, necessarily the unique fixed point \(\infty\) of \(t\). Hence it consists of translations: every affine linear scaling of 2-power order in an even field is trivial. Because \(L\cap G\) is normal in \(L\), all of \(L\) preserves its unique common fixed point. In fact the semilinear involution in \(L\) differs from \(\tau\) by an element of \(L\cap G\), so it has form \(x\mapsto x^q+a+b\) for a translation in the bank stabilizer. The involution condition says \(b+b^q=1\). This argument applies irrespective of other projectivities in the bank stabilizer.

## Exact all-size product formula

The translations of trace in \(\{0,1\}\), modulo \(\{0,1\}\), form a binary group \(U\) of order \(q\) acting on the \(N\) finite \(\tau\)-cycles: conjugation by \(\tau\) changes \(b\) to \(b^q\), differing by at most the translation \(t\) internal to every cycle. Let \(U_0\) be its trace-zero subgroup. Cycles split into \(q/2\) blocks according to trace residue \(x+x^q\bmod\{0,1\}\), with \(q/2\) cycles in each block. On a block the action is \(U/\langle b_c\rangle\), where \(b_c=x+x^q+a\bmod\{0,1\}\) is the corresponding trace-one element. Indeed a single cycle is two translation pairs \(\{x,x+1\}\) and \(\{x^q+a,x^q+a+1\}\), so its stabilizer in \(U\) is exactly \(\{0,b_c\}\). The orbit size is \(q/2\), exhausting the block; all trace-one \(b_c\)'s occur once.

For a dimension-\(d\) subgroup \(W\) not contained in \(U_0\), set \(L_d=2^{d-1}\). There are \(L_d\) blocks whose \(b_c\) lies in \(W\); their \(W\)-orbits have size \(L_d\), and the other blocks have orbits of size \(2L_d\). Therefore the generating polynomial for \(W\)-invariant cycle sets is
\[
F_d(x)=(1+x^{L_d})^{q/2}
 (1+x^{2L_d})^{(q/2-L_d)\,q/(4L_d)}.
\]
The number of such \(W\) is \(2^{f-d}\left[{f-1\atop d-1}\right]_2\): first choose \(W\cap U_0\), then the trace-one coset completing it.

Put \(c_d=\prod_{i=1}^{d-1}(1-2^i)\). A mixed actual stabilizer of dimension \(s\) satisfies \(\sum_{d=1}^s2^{s-d}\left[{s-1\atop d-1}\right]_2 c_d=1\), while a stabilizer inside \(U_0\) contributes zero to this sum over its subgroups. To check the identity, put \(n=s-1,k=d-1\) and rewrite \(\left[{n\atop k}\right]_2 c_{k+1}=(-1)^k\prod_{i=0}^{k-1}(2^{n-i}-1)\). The resulting sum \(A(n)\) obeys \(A(n)=2^n-(2^n-1)A(n-1)\) starting at 1. Thus the weighted subspace count is the exact indicator of descent.

An obstructed projective orbit contributes \(q\) representatives among the fixed banks of our chosen \(\tau\). All its coset lifts are translated (otherwise an odd power gives an involution). The orbit contributes exactly \(|G|\) pairs of a representative and stabilizing lift; the translated class has \(|G|/q\) elements, and conjugacy makes the count uniform across those lifts. So divide the number of obstructed banks invariant by our chosen \(\tau\) by \(q\). Since translations fix infinity, at each \(m\) it is the same with or without that singleton. The resulting exact formula is
\[
\boxed{\displaystyle
O_{4m}(q)=O_{4m+1}(q)
=\frac1q\left[\binom{N}{m}
-\sum_{d=1}^f c_d\,2^{f-d}\left[{f-1\atop d-1}\right]_2[x^m]F_d(x)\right].}
\]
At the other two size residues the count is zero.

## Small cases and consequences

Two chosen cycles descend precisely when their two trace residues agree: a trace-one translation either fixes both cycles, which means that their \(b_c\)'s are equal, or swaps them; the block structure means a swap also needs equal trace residues. Conversely equal residues give the common \(b_c\). There are \((q/2)\binom{q/2}{2}\) such pairs among \(\binom{q^2/4}{2}\), giving the closed \(q^2(q-2)/32\) count. A single cycle always descends. For odd \(m\), only \(d=1\) can contribute to the subtraction since every nontrivial orbit size for a mixed \(d\ge2\) is even. Thus odd \(m\) needs just one binomial convolution, not full subspace inversion. Over \(\mathbf F_{64}\) there are exactly 12 obstructed classes at each of sizes 8 and 9, and 56 at each of sizes 12 and 13.

**Archive transfer.** [The two-mark comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/frobenius-two-ordered-marks-and-density.md) separates chart stabilizers from unmarked comparison. [Guarded allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) suggests preserving the trace bit at the quotient; [the mixed-direction matroid card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/mixed-return-norm-code-matroid.md) illustrates passing from a single mark to its joint coefficient geometry. These are finite chart counts, not an absolute-shtuka construction.

The replay checks every translated cycle union over \(\mathbf F_4,\mathbf F_{16},\mathbf F_{64}\) against the product formula, and independently verifies 294 chart cases against ordered-triple enumeration of semilinear involutions.

```js
console.log((() => {
function bin(n,k){if(k<0||k>n)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a;}
function gauss(n,k){let a=1n,b=1n;for(let i=0;i<k;i++){a*= (1n<<BigInt(n-i))-1n;b*=(1n<<BigInt(k-i))-1n;}return a/b;}
function formula(q,m){const f=Math.log2(q);let z=bin(q*q/4,m),c=1n;
 for(let d=1;d<=f;d++){
   const l=2**(d-1),n1=q/2,n2=(q/2-l)*q/(4*l);
   let hits=0n;
   for(let b=0;b<=n2&&2*l*b<=m;b++)if((m-2*l*b)%l===0)hits+=bin(n2,b)*bin(n1,(m-2*l*b)/l);
   z-=c*BigInt(q/(2*l))*gauss(f-1,d-1)*hits;c*=BigInt(1-2*l);
 }
 if(z%BigInt(q))throw Error("noninteger");return z;
}
function replay(q,pol){
 const Q=q*q,I=Q;
 function mul(a,b){let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&Q)a^=pol;}return r;}
 function pow(a,n){let b=1;for(;n;n>>=1,a=mul(a,a))if(n&1)b=mul(a,b);return b;}
 const F=Array.from({length:Q+1},(_,i)=>i===I?I:pow(i,q)), inv=F.map((_,a)=>pow(a,Q-2));
 const a=F.findIndex((b,a)=>(a^b)===1),tau=x=>x===I?I:F[x]^a;
 const C=[];for(let x=0;x<Q;x++){const c=[x,tau(x),x^1,tau(x)^1];if(x===Math.min(...c))C.push(c);}
 const cyc=new Map();C.forEach((c,i)=>c.forEach(x=>cyc.set(x,i)));
 const A=[];for(let b=0;b<Q;b++)if((b^F[b])===1)A.push(C.map(c=>cyc.get(c[0]^b)));
 const delta=(x,y)=>x===y?0:x===I||y===I?1:x^y;
 const evalN=(x,y,z,p)=>p===x?I:mul(mul(delta(p,y),delta(z,x)),inv[mul(delta(p,x),delta(z,y))]);
 function direct(B){
  const base=B.slice(0,3),back=[];
  for(let x=0;x<=Q;x++)back[evalN(...base,x)]=x;
  const set=new Set(B);
  for(const x of B)for(const y of B)if(x!==y)for(const z of B)if(z!==x&&z!==y){
   const g=p=>back[evalN(x,y,z,p)];
   if(!B.every(p=>set.has(g(p))))continue;
   const h=p=>g(tau(p));
   if(base.every(p=>h(h(p))===p))return true;
  }
  return false;
 }
 let tested=0,totals=Array(C.length+1).fill(0n);
 for(let mask=0;mask<2**C.length;mask++){
  const L=C.map((_,i)=>i).filter(i=>mask>>i&1);
  const yes=A.some(m=>L.every(i=>mask>>m[i]&1));
  if(!yes)totals[L.length]++;
  if(L.length>=1&&L.length<=2)for(const e of [0,1]){
   const B=L.flatMap(i=>C[i]);if(e)B.push(I);
   if(direct(B)!==yes)throw Error([q,mask,e,yes].join());tested++;
  }
 }
 if(totals.some((z,m)=>z!==formula(q,m)))throw Error("cycle census "+q);
 return {q,tested,counts:totals.map(x=>String(x/BigInt(q)))};
}
return [replay(2,7),replay(4,19),replay(8,67),[16,32,64,128].map(q=>[q,...[2,3,4].map(m=>String(formula(q,m)/BigInt(q)))])];
})());
```
