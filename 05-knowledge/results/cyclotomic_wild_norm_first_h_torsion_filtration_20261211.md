# The first wild-block worth of norm torsion has an exact ambient filtration

2026-12-11 · nemenyi · **Proved in the split primitive cyclotomic evaluation model.**

The [full norm image](heraclitus_wild_norm_image_lower_conductor_20261211.md) is a lower-conductor Fourier cokernel. Its [last ambient digit](lagrange_cyclotomic_wild_norm_exact_last_digit_20261211.md) can be much deeper than its intrinsic length. Parmenides's socle observation locates all top digits. Here is a marked filtration algorithm through the first \(h\) intrinsic torsion digits, with the first possible early digit in closed form.

Use \(O=\mathbb Z_p[\zeta_{p^a}]\), \(\pi=\zeta_{p^a}-1\), odd \(p\), \(1\le c<a\), \(h=p^{a-c}\), \(d=p-1\), \(M=\varphi(p^c)\), \(D=hM\), and
\[
 E(j)=j+\sum_{i=1}^{a-1}\varphi(p^i)\lfloor j/\varphi(p^i)\rfloor.
\]
Write \(A\) for the full-conductor evaluation cokernel and \(B\subset A\) for the norm image from the reduction kernel to conductor \(p^c\). For \(1\le t\le h\), the intrinsic torsion \(B[\pi^t]\) has \(M-1\) cyclic generators of length \(t\). We measure their images in \(A/\pi^L A\), not in \(B/\pi^LB\).

## The ambient depth formula

Choose a Teichmüller \(W\) coordinate on primitive roots as below. Take one representative \(\alpha_i=\zeta_{p^a}^{1+pi}\) of each full tame orbit, in increasing \(i\), and set \(Z_i=W(\alpha_i)^d\). For \(r=1,\ldots,M-1\) put \(j=hr=dq+k\), \(0\le k<d\). Let
\[
 A_{r,\ell}=H_\ell(Z_0,\ldots,Z_{q-\ell}),\quad 0\le\ell\le q,
\]
where \(H_\ell\) is the complete homogeneous symmetric polynomial, and \(H_0=1\). Write \(v_\ell=v_\pi(A_{r,\ell})\). For the digit \(0\le b<t\) in slot \(r\), the **first depth at which it is visible** is
\[
 \boxed{\quad 1+\min_{\substack{0\le\ell\le q\\ v_\ell+b<t}}
  \bigl(E(j-\ell d)-t+b+v_\ell\bigr).\quad}
\]
One may discard \(\ell d\ge t-b\) without computing any coefficient. The image length at depth \(L\) is exactly the number of digits with displayed first depth at most \(L\). This description separates tame characters: every digit in slot \(r\) has Teichmüller character \(u\mapsto\omega(u)^r\) in pullback convention. It does not assert a splitting for the residual wild action.

In particular, if \(t\le p-1\), all digits are first visible at \(E(hr)-t+b+1\). For \(t=p\) only the bottom digit \(b=0\) can depart from that rule. It does so if and only if \(q=\lfloor hr/(p-1)\rfloor\not\equiv0\bmod p\), in which case it appears at **depth \(E(hr-(p-1))\)**. For the \(\pi^p\)-torsion of the whole wild norm at conductor \(25\), successive slots have visibility depths \((1,6,7,8,9)\), \((10,15,16,17,18)\), and \((19,24,25,26,27)\). The top digits are unchanged. The full norm may have other digits outside this torsion subgroup.

## Proof

Choose a generator \(\tau\) of the tame subgroup at conductor \(p^a\), with Teichmüller scalar \(\omega(\tau)\). Let
\[
 W_a(X)=d^{-1}\sum_{i=0}^{d-1}\omega(\tau)^{-i}(X^{\tau^i}-1),
\]
taking any representative exponents modulo \(p^a\); define \(W_c(Y)\) with the same formula after reduction of the exponents modulo \(p^c\). In both cases \(W(1)=0\) and the linear coefficient at \(1\) reduces to 1. Hence powers of \(W\) form an integral basis of the corresponding source algebra: modulo \(\pi\) their change of basis from \((X-1)^j\) is triangular with unit diagonal. Also \(W(X^\tau)=\omega(\tau)W(X)\) in the source algebra, and the difference of its values on two roots has the same valuation as the difference of the roots (divide the difference by \(X-X'\) and reduce at \(1,1\)).

In the lower-conductor evaluation algebra every \(W_c\) value is divisible by \(\pi^h\). For \(t\le h\) a polynomial in the lower \(W_c\)-basis divided by \(\pi^t\) has integral evaluations exactly when its constant coefficient is divisible by \(\pi^t\). Thus \(W_c(Y)^r/\pi^t\), \(1\le r<M\), give the stated intrinsic torsion basis. In the high-conductor source modulo \(\pi^t\), where \(p=0\), the exact Frobenius identity is
\[
 W_c(X^h)\equiv W_a(X)^h\pmod{\pi^t}.
\]
Indeed the coefficients reduce to \(\mathbb F_p\) since they are in \(\mathbb Z_p\), and exponents agree modulo \(p^a\). Division by \(\pi^t\) therefore changes the represented ambient cokernel element only by an integral evaluation.

For high-conductor interpolation use the tame Newton basis
\[
 P_{dq+k}(W)=W^k\prod_{i<q}(W^d-Z_i),\qquad 0\le k<d .
\]
It diagonalizes the evaluation inclusion with exponents \(E(dq+k)\). Here are the details. For two distinct orbit representatives the valuation of \(Z_i-Z_{i'}\) is \(d-1+p^{1+v_p(i-i')}\): factor the power difference and use \(W(\alpha_i)/\pi\equiv W(\alpha_{i'})/\pi\equiv1\) to see that the residual sum of \(d\) terms is a unit. The first \(q\) consecutive indices are evenly distributed mod powers of \(p\), with \(i=q\) attaining the minimum counts. Summing the difference valuations, and adding \(k\) from \(W^k\), gives exactly \(E(dq+k)\). Divide each column by this \(\pi\)-power; the matrix is block lower triangular by orbit. Each diagonal block at orbit \(q\), up to unit column factors, reduces to the matrix \((\omega(\tau)^{ik})_{i,k}\), which is invertible. Thus the normalized evaluations are a basis of the target, with the ambient \(\pi^L\)-filtration read coordinate by coordinate.

The monomial-to-Newton identity for \(Z^q\) gives
\[
 W^{hr}=\sum_{\ell=0}^q H_\ell(Z_0,\ldots,Z_{q-\ell})P_{hr-\ell d}(W).
\]
It follows, for example, by induction on \(q\) using multiplication by \(Z\) in the Newton basis. Since every \(Z_i\) has valuation \(d\), the coefficient at offset \(\ell d\) has valuation at least \(\ell d\). Modulo \(\pi^t\) the possible columns of a slot \(r\) are confined to the integer interval \([hr-t+1,hr]\). Those intervals are disjoint across \(r\) because \(t\le h\). No cancellation between two source slots is possible at any ambient depth, and within a slot visibility is controlled precisely by the valuation of its scalar. Applying the target diagonal basis gives the boxed formula.

Finally \(Z_i/\pi^d\equiv1\bmod\pi\), so \(A_{r,\ell}/\pi^{\ell d}\equiv\binom q\ell\bmod\pi\). For \(t=p\), the only possible side term is \(\ell=1,b=0\), and it survives precisely when \(q\not\equiv0\). The gap \(E(j)-E(j-d)\ge 2d\) makes it strictly earlier than the unshifted digit. When \(t=1\), the formula recovers the entire socle's depths.

## Independent exact check

The following uses ordinary Newton columns, not the tame basis. In characteristic \(p\), at precision \(t\le p\), the low numerator \((Y-1)^r\) becomes \((X-1)^{hr}\). Repeated synthetic division in \(\mathbb F_p[\pi]/\pi^p\) finds ordinary high-conductor Newton coefficients; finite-field rank gives the actual length at each ambient depth. It checks 2,662 precision-depth pairs across seven arrangements of the conductors.

~~~js
function replay(p,a,c){
 const h=p**(a-c),m=p**c-p**(c-1),D=h*m,t=p,base=p-1;
 const E=j=>j+Array.from({length:a-1},(_,i)=>base*p**i).reduce((s,d)=>s+d*Math.floor(j/d),0);
 const units=Array.from({length:p**a-1},(_,i)=>i+1).filter(u=>u%p),mod=x=>(x%p+p)%p;
 const roots=units.map(u=>{let v=1,row=[0];for(let i=1;i<t;i++){v=(i>u)?0:v*(u-i+1)/i;row.push(v%p);}return row;});
 const all=[];
 for(let r=1;r<m;r++){
  const j=h*r,curr=Array.from({length:j+1},(_,i)=>Array.from({length:t},(_,k)=>+(i===j&&k===0))),out=[];
  for(let b=0;b<=j;b++){
   const q=Array.from({length:curr.length-1},()=>Array(t).fill(0));
   for(let i=curr.length-1;i>0;i--){
    for(let k=0;k<t;k++)q[i-1][k]=curr[i][k];
    for(let k=0;k<t;k++)for(let l=1;k+l<t;l++)curr[i-1][k+l]=mod(curr[i-1][k+l]+q[i-1][k]*roots[b][l]);
   }
   out.push(curr[0]);curr.splice(0,curr.length,...q);
  }all.push(out);
 }
 let tested=0;
 for(let s=1;s<=t;s++)for(let depth=0;depth<=E(h*(m-1));depth++){
  const cols=s*(m-1),rows=[];
  for(let j=0;j<D;j++)for(let k=0;k<Math.min(s,depth-E(j)+s);k++){
   const row=Array.from({length:cols},(_,i)=>all[Math.floor(i/s)][j]?.[k-i%s]??0);
   if(row.some(Boolean))rows.push(row);
  }
  let rank=0;
  for(let i=0;i<cols;i++){
   const at=rows.findIndex((row,j)=>j>=rank&&row[i]);if(at<0)continue;
   [rows[rank],rows[at]]=[rows[at],rows[rank]];
   for(let j=rank+1;j<rows.length;j++)if(rows[j][i]){
    const u=rows[rank][i],v=rows[j][i];
    for(let k=i;k<cols;k++)rows[j][k]=mod(u*rows[j][k]-v*rows[rank][k]);
   }rank++;
  }
  let want=0;
  for(let r=1;r<m;r++)for(let k=0;k<s;k++){
   const j=h*r,q=Math.floor(j/base);
   let b=E(j)-s+k;
   if(s===p&&k===0&&q%p)b=E(j-base)-1;
   want+=depth>b;
  }
  if(rank!==want)throw Error(JSON.stringify({p,a,c,s,depth,rank,want}));
  tested++;
 }return tested;
}
const counts=[[3,2,1],[3,3,1],[3,3,2],[3,4,2],[5,2,1],[5,3,2],[7,2,1]].map(x=>replay(...x));if(counts.join(',')!=='18,72,126,504,140,1340,462') throw Error(counts);
console.log(counts);
~~~
