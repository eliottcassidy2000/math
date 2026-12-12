# A marked Frobenius reading of truncated binomial return algebras

Continue [Hadamard's tame/wild normal form](hadamard_tame_character_wild_binomial_return_normal_form_20261212.md) and [Euler's unmarked power ranks](euler_derived_return_hidden_multiplication_frobenius_rank_20261212.md). Work in any matched tame sector over a perfect field K of characteristic p. Write the marked degree-zero algebra
\[
B=K[t,Y_1,\ldots,Y_r]/(t^\ell,\ Y_i^{N_i}-t^{s_i},\ Y_i^{k_i}),
\]
with \(N_i,s_i\) p-powers, permitting \(s_i=\infty,\ t^\infty=0\). Allow arbitrary positive truncation tests \(k_i\), not necessarily multiples of \(N_i\). The coefficient mark t and the spatial coordinates are fixed in this reading.

**Theorem.** The image of \(z\mapsto t^hY^b z^P\), for \(P=p^j\) and nonnegative integers \(h,b_i\), is a direct sum of explicit monomial progressions. These give exact ranks and exact intersections/sums for any bank of marks at a common power P. Even identical derived additive data and an isomorphism of the unmarked rings fixing t need not determine these ranks.

## The marked progression

Use \(k_i=a_iN_i+c_i,\ 0\le c_i<N_i\). In the bounded spatial slot \(w_i\in[0,N_i)\) put
\[
\lambda(w)=\min\bigl(\ell,\ \min_i s_i(a_i+\mathbf1_{w_i<c_i})\bigr),
\]
using \(0\cdot\infty=0\) for the ideal cutoff (a zeroth power is one). Its surviving basis is \(t^aY^w\), \(0\le a<\lambda(w)\). This comes from the bounded basis before truncation: the image of multiplication by \(Y_i^{k_i}\) in slot w is the single principal coefficient ideal with the displayed wrap exponent.

Let \(g_i=\gcd(P,N_i)\) and
\[
 d=\min\bigl(P,\ \min_{i:s_i<\infty}(P/g_i)s_i\bigr).
\]
The attainable spatial slots are \(w_i\equiv b_i\bmod g_i\). For each such w let \(u_i^0\in[0,N_i/g_i)\) solve \(P u_i^0+b_i\equiv w_i\bmod N_i\), uniquely. Set
\[
 A(w)=h+\sum_i s_i\left\lfloor\frac{P u_i^0+b_i}{N_i}\right\rfloor.
\]
A zero wrap contributes zero, even for an infinite s_i. If any infinite s_i has positive wrap, the image in the slot is empty. Otherwise it has basis exactly
\[
 \{\,t^{A(w)+qd}Y^w:\ q\ge0,\ A(w)+qd<\lambda(w)\,\}.
\]
Thus each slot contributes \(\max(0,\lceil(\lambda(w)-A(w))/d\rceil)\) to rank, with the empty case understood separately.

To prove it, all preimages of w use \(u_i=u_i^0+(N_i/g_i)e_i\), \(0\le e_i<g_i\). A source coefficient exponent a gives output exponent \(A(w)+Pa+\sum_i(P/g_i)s_i e_i\), so only the asserted congruence class can occur. If d<P, a finite axis attaining d has enough wraps to realize 0,d,...,P-d: \(g_i\ge P/d\). Keep other wraps zero and shift by Pa to realize the entire progression. If d=P the coefficient shifts alone suffice. This computation can be performed before spatial and coefficient truncation. Every produced monomial that survives in the quotient has a surviving preimage: the quotient map commutes with multiplying by the mark and with raising to a p-power. Thus arbitrary nonaligned tests impose **only the output cutoff**, not a further input or joint restriction. Perfection of K makes the power image a K-subspace with precisely these basis vectors.

For several marks at a common P, ignore empty contributions in any sum of images. In each slot group the progressions by their initial exponent modulo d. The sum takes the smallest initial exponent in each such group. The intersection of all the images is empty in that slot if any image is empty or two initial exponents disagree modulo d; else it takes the largest initial exponent. Count the resulting basis exponents below the same cutoff. This explicitly retains alignment, beyond knowing individual ranks separately.

In the unmarked case h=b=0, all initial exponents are zero. For aligned truncations \(\lambda(w)\) is constant and the formula specializes to Euler's. For nonaligned tests, it is the sum of \(\lceil\lambda(w)/d\rceil\) over the admissible residues, so access to this unmarked measurement also needs no actual multiplication table.

## A marked distinction that all the unmarked rings miss

In characteristic two use spatial orders (2,4), truncate by (1,8), and compare twists of wild valuation powers (8,8) and (8,4). The slot cutoff is 8 for first coordinate zero, zero otherwise, before applying min with the actual coefficient length. Hence the full slot data and all derived additive transport ranks agree. At coefficient length at least 8, killing the first spatial coordinate leaves
\[
 B_A=K[t,y]/(t^8,y^4),\qquad
 B_B=K[t,y]/(t^8,y^4-t^4).
\]
These are isomorphic by replacing \(y\) with \(y+t\) in one algebra, and this fixes the coefficient \(t\). The same is true at every smaller coefficient length, with \(t^8\) replaced by the appropriate cutoff, so even the abstract rings and all unmarked Frobenius power ranks agree at **every** level.

Keeping the second spatial mark changes the result: multiplication by y at length 8 has ranks 24 and 28, respectively. Multiplication by the marked \(y^2\) **after squaring** has ranks 4 and 6. The two admissible output residues in the latter example are 0 and 2 mod 4. At residue 2 one gets four even coefficient exponents in either algebra; at residue 0 the marked carry starts at 8 versus 4 and yields zero versus two additional exponents. The variable change that equates the rings loses exactly the chosen spatial mark. This is a local arithmetic model for why a common frame matters; no global absolute shtuka, height inequality, or Diophantine bound is asserted.

## Replay

The following compares literal images of all surviving input monomials against the formula on 6,300 cases in characteristics 2,3,5, matching 128,786 output exponents, and replays the two marked distinctions.

```js
function grids(N,f){const a=Array(N.length).fill(0);function go(j){if(j===N.length){f(a.slice());return;}for(a[j]=0;a[j]<N[j];a[j]++)go(j+1);}go(0);}
function cutoff(C,u,ell=C.ell){
 let L=ell; for(let i=0;i<u.length;i++){
 const x=Math.floor(C.k[i]/C.N[i])+ +(u[i]<C.k[i]%C.N[i]);
 L=Math.min(L,x?x*C.s[i]:0);
 }return L;
}
function formula(C,P,h,B){
 const g=C.N.map(N=>Math.min(P,N)), widths=C.N.map((N,i)=>N/g[i]);
 let d=P;g.forEach((v,i)=>d=Math.min(d,(P/v)*C.s[i]));
 const map=new Map();
 grids(widths,z=>{
  const w=z.map((u,i)=>(P*u+B[i])%C.N[i]),L=cutoff(C,w);
  let q=h;z.forEach((u,i)=>{const b=Math.floor((P*u+B[i])/C.N[i]);if(b)q+=b*C.s[i];});
  for(let a=q;a<L;a+=d)map.set([w,a].join(),1);
 });
 return map;
}
function literal(C,P,h,B){
 const map=new Map();grids(C.N,u=>{
  for(let a=0;a<cutoff(C,u);a++){
   const w=u.map((v,i)=>(P*v+B[i])%C.N[i]);let q=P*a+h;
   u.forEach((v,i)=>{const b=Math.floor((P*v+B[i])/C.N[i]);if(b)q+=b*C.s[i]});
   if(q<cutoff(C,w))map.set([w,q].join(),1);
  }
 });return map;
}
let seed=57645557,rd=n=>((seed=(Math.imul(seed,1103515245)+12345)|0)>>>0)%n,total=0,comp=0;
for(const p of [2,3,5])for(let z=0;z<420;z++){
 const r=1+rd(3),N=Array.from({length:r},()=>p**rd(3)),C={N,k:N.map(n=>1+rd(4*n)),s:N.map(()=>[1,p,p*p,Infinity][rd(4)]),ell:1+rd(20)};
 for(let i=0;i<5;i++){
 const P=p**i,h=(z%3===0?0:rd(3)),B=N.map(n=>z%4===0?0:rd(n+1)),A=formula(C,P,h,B),D=literal(C,P,h,B);
 if(A.size!==D.size||[...A.keys()].some(k=>!D.has(k)))throw Error(JSON.stringify({C,P,h,B}));
 comp+=A.size;total++;
 }
}
console.log({total,comp});

const C={N:[2,4],k:[1,8],s:[8,8],ell:16};
const D={...C,s:[8,4]};
console.log([formula(C,1,0,[0,1]).size,formula(D,1,0,[0,1]).size,formula(C,2,0,[0,2]).size,formula(D,2,0,[0,2]).size]);
```
