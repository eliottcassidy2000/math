# Reconstruct a marked binomial return chart from axis annihilation tests

Work over a fixed field K with the finite chart
\[
B=K[t,Y_1,\ldots,Y_r]/(t^\ell,\ Y_i^{N_i}-t^{s_i},\ Y_i^{k_i}).
\]
Here the orders and exponents may be arbitrary positive integers, and s_i=infinity means a zero right-hand side. The coefficient and ordered spatial marks are fixed. This is the local monomial setting of [Kaczynski's marked power images](https://github.com/eliottcassidy2000/math/blob/688259a91cfdb4c64ecdef93b4beabe498388ed6/05-knowledge/results/kaczynski_marked_frobenius_images_non_aligned_returns_20261212.md), not a construction of an absolute shtuka.

**Theorem.** Just four types of nilpotence orders recover the entire presented ring with all these marks; neither the original periods, original spatial cutoff tests, nor a Frobenius power map need be supplied. Read
\[
 L=\operatorname{ord}_B(t),\quad
 d_i=\operatorname{ord}_{B/tB}(Y_i),\quad
 h_i=\operatorname{ord}_B(Y_i),\quad
 v_i=\operatorname{ord}_{B/Y_iB}(t)
\]
where order is the first positive exponent killing the element. Then the canonical marked presentation uses t^L=0, Y_i^{h_i}=0 and
\[
 Y_i^{d_i}=
 \begin{cases}
 t^{v_i} & v_i<L,\\
 0 & v_i=L .
 \end{cases}
\]
Two charts with the same coefficient field have a mark-preserving isomorphism iff their tuples agree. The same isomorphism descends to the whole t-adic quotient tower beneath this top chart. Unmarked coefficient change, ordered spatial mark loss, and trace maps are distinct questions.

## Proof

Before truncation by the powers Y_i^{k_i}, use distinct spatial residues w_i from 0 through N_i-1 as a free coefficient basis. In residue w, multiplying by Y_i^{k_i} imposes the principal coefficient cutoff s_i times max(0,ceil((k_i-w_i)/N_i)). A zero multiplier imposes a zero length even when s_i is infinite; a positive multiplier of infinity imposes no cutoff. Every cutoff is maximal at w=0. Thus the global order of t is the length in residue zero, namely min(ell, min_i s_i ceil(k_i/N_i)).

At t=0, d_i=min(N_i,k_i). At Y_i=0, dropping its spatial coordinate imposes exactly the additional coefficient relation t^{s_i}=0. The largest length among the other residue slots is again at the origin, so v_i=min(L,s_i): the original contribution s_i ceil(k_i/N_i) is never below s_i. If v_i<L, necessarily k_i>N_i (otherwise the global cutoff already kills t^{s_i}); hence d_i=N_i and the nonzero wrap is precisely t^{v_i}. In all other cases Y_i^{d_i}=0: either the spatial cutoff itself enforces this or the coefficient power in the old wrap vanishes.

These are relations in B. Conversely, in the canonical presentation t^ell and all original Y_i^{k_i} vanish since L≤ell and h_i≤k_i. An original wrap is either the displayed nonzero one or involves powers of Y_i and t that vanish under the canonical relations. Thus the two relations ideals coincide.

## Rank realization without the multiplication table

Multiply by marked monomials as linear maps and inspect only ranks. The orders L and h_i are first zero ranks. For d_i test containment of Y_i^j B in tB by equality of the rank of the concatenation [Y_i^j,t] with rank(t). For v_i do the symmetric test with [t^j,Y_i]. All four conditions are monotone in j, so binary search suffices with a known ambient dimension as upper bound. Equivalently v_i is the last growth position of the dimension of the chart modulo Y_i along coefficient truncations.

For the two charts K[t,y]/(t^8,y^4) and K[t,y]/(t^8,y^4-t^4), one gets (L,d,h,v)=(8,4,4,8) versus (8,4,8,4). In particular, this axis statistic detects the wrap without considering squaring at all. It distinguishes exactly the original exponents visible at the top cutoff; e.g. a wrap with coefficient order already past L is not recoverable.

## Literal check

Across 3,600 truncated charts in characteristics 2,3,5, construct the tuples solely from image space containments. The resulting marked basis bijection matched 198,119 multiplication actions; 1,624 axes had visible nonzero wrap and 5,594 did not.

```js
function verify(){
 let seed=0x19267021, rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return Math.floor(seed/4294967296*n);};
 function coords(N,fn){const u=N.map(()=>0);function go(i){if(i===N.length){fn(u.slice());return;}for(let x=0;x<N[i];x++){u[i]=x;go(i+1);}}go(0);}
 function cutoff(C,w){let v=C.L;for(let i=0;i<w.length;i++){const e=Math.ceil((C.k[i]-w[i])/C.N[i]);if(e<=0)return 0;v=Math.min(v,e*C.s[i]);}return v;}
 function basis(C){const b=[];coords(C.N,w=>{for(let j=0;j<cutoff(C,w);j++)b.push([j,...w]);});return b;}
 function mult(C,x,i,h){const z=x.slice();if(i===0)z[0]+=h;else {z[i]+=h;const q=Math.floor(z[i]/C.N[i-1]);z[i]%=C.N[i-1];if(q)z[0]+=q*C.s[i-1];}return z[0]<cutoff(C,z.slice(1))?z:null;}
 const key=x=>x.join(",");
 let trials=0,actions=0,visible=0,invisible=0;
 for(const p of [2,3,5])for(let trial=0;trial<1200;trial++){
  const r=1+rand(3),N=Array.from({length:r},()=>p**rand(2)),C={N,L:1+rand(11),k:N.map(n=>1+rand(3*n)),s:N.map(()=>[1,p,p*p,Infinity][rand(4)])};
  const B=basis(C);
  const img=(i,h)=>new Set(B.map(x=>mult(C,x,i,h)).filter(Boolean).map(key));
  const nil=(i,Q)=>{let j=1;while([...img(i,j)].some(x=>!Q.has(x)))j++;return j;};
  const zero=new Set(), l=nil(0,zero), T=img(0,1);
  const d=N.map((_,i)=>nil(i+1,T)), h=N.map((_,i)=>nil(i+1,zero)), sig=N.map((_,i)=>nil(0,img(i+1,1)));
  visible+=sig.filter(x=>x<l).length;invisible+=sig.filter(x=>x===l).length;
  const D={L:l,N:d,k:h,s:sig.map(x=>x===l?Infinity:x)},F=basis(D);
  if(F.length!==B.length)throw Error("dimension");
  function translate(x){let z=B[0].map(()=>0);for(let i=0;i<x.length&&z;i++)z=mult(C,z,i,x[i]);return z;}
  const tab=new Map();for(const x of F){const y=translate(x);if(!y||tab.has(key(y)))throw Error("basis");tab.set(key(y),x);}
  for(const x of F)for(let i=0;i<=r;i++){const a=mult(D,x,i,1),b=mult(C,translate(x),i,1);if((a===null)!==(b===null)||a&&key(a)!==key(tab.get(key(b))))throw Error("action");actions++;}
 trials++;
 }
 return {trials,actions,visible,invisible};
}
console.log(verify());
```
