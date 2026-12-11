# Odd-prime bordered root resonances come in towers

The [first bordered square-root resonance](https://github.com/eliottcassidy2000/math/blob/db33e260f8d620402b6e0c36ad9ffa5b5dc35a6f/05-knowledge/results/gauss_first_bordered_root_determinant_resonance_20261211.md) is not the beginning of a continuously resonant regime. The original one-box Schur term explains **all** sizes until nearly the square of the first scale (with the stated shift at three). Precisely at the next boundary, two different two-box Schur modes appear on the two neighboring sizes. This concerns the full common-branch determinant; the anchored minor has a different mechanism.

## Statement

Use the notation of the source: \(p\) odd, \(L=s_x+s_y\ge2\), \(T,U\) the scaled Möbius nodes, and \(H\) the determinant divided by the spatial Vandermondes, the leading Taylor product and harmless unit row/column factors. Write \(d_j=[X^j]\sqrt{1-X}\). Let \(\epsilon=1\) at \(p=3\), and zero otherwise. Put
\[
 N=p^{L+\epsilon},\quad J=p^{2L+\epsilon},
 \quad A=\sum T_i,\quad B=\sum U_i .
\]
For every \(n\le J-2\) not divisible by \(N\), \(H\) is a unit for all nodes. For each multiple of \(N\) in this range, put \(b=v_p(n)-L-\epsilon\), so \(0\le b<L\). Then as restricted power series,
\[
 p^b H=p^b+c A B +p^L E(T,U),\qquad
 c=p^{L+b}\frac{d_n}{d_{n-1}}\in\mathbb Z_p^\times .
\]
Thus at \(b=0\) there is the ordinary first-digit resonance, whereas at \(b>0\) generic nodes lose \(b\) powers from the principal Taylor valuation, not gain them. The same congruence with \(b=L\) holds at \(n=J\).

At \(n=J-1\) and \(p\ne5\), the sole competitor modulo \(p\) is the Schur mode \((2)\):
\[
 H\equiv 1+c_2 h_2(T)h_2(U)\pmod p,\qquad
 c_2=p^{2L}d_J/d_{J-2}\text{ a unit}.
\]
Here \(h_2(T)=\sum_{i\le j}T_iT_j\). At \(p=5\) this coefficient has valuation one instead, and \(H\) is a unit at \(J-1\). At \(n=J+1\), for every odd prime, the sole competitor is the mode \((1,1)\):
\[
 H\equiv1+c_{11} e_2(T)e_2(U)\pmod p,\qquad
 c_{11}=p^{2L}d_{J+1}/d_{J-1}\text{ a unit},
\]
where \(e_2(T)=\sum_{i<j}T_iT_j\).

## Weight proof

In the Cauchy–Binet expansion of the source, replacing principal index \(j<n\) by a new index \(i\ge n\) costs \(w(i)-w(j)\), with \(w(j)=Lj+v_p(d_j)\). The valuation of \(d_j\) for \(j\ge1\) is the carry count for doubling \(j-1\), minus \(v_p(j)\); this is the Catalan formula \(d_j=-C_{j-1}/2^{2j-1}\). For \(j<J\) this is at most \(2L\). At \(p\ge5\) this follows from the total digit count. At three, when all \(2L+1\) possible positions carry, the first input digit of \(j-1\) must be two, so a factor of three is subtracted. Also \(v_p(d_J)=0\): \(J-1\) has all base-\(p\) digits equal to \(p-1\). Therefore any cross-boundary swap of distance at least three costs at least \(L\) throughout the stated range.

The remaining weights are governed exactly by
\[
 w(j)-w(j-1)=L+v_p(2j-3)-v_p(j).
\]
For \(1\le j<J\) a negative jump occurs only at a multiple of \(N\), and has magnitude at most \(L-1\). Its immediate neighbors have jumps at least \(L\), since their indices are not divisible by \(p\). Thus a swap of distance two costs at least one for \(n\le J-2\); when \(n\) is a multiple of \(N\), that distance-two cost is at least \(L-b\), since it spans the boundary jump at \(n\). The sole distance-one swap is \(n-1\to n\), of cost \(-b\) at a multiple of \(N\), strictly positive otherwise. A term with several swaps can be matched in any order. If it uses the distance-one swap, all others have distance at least three; if not, every swap obeys the other lower bounds. Consequently after multiplication by \(p^b\) the only terms surviving modulo \(p^L\) are the principal term and the distance-one swap. Both Schur factors of that swap are coordinate sums.

At \(J\) the same reasoning holds with jump \(-L\); its adjacent increments are \(L+v_p(5)\) and \(L\). Those two numbers also give the only distance-two ties for the neighboring sizes: \(J-2\to J\) at \(J-1\), except at five, and \(J-1\to J+1\) at \(J+1\). In each case the distance-one swap there has strictly positive cost, so no multiple swap can contribute at valuation zero. The Schur shapes of those respective two-step swaps are \((2)\) and \((1,1)\), giving the formulas. Convergence after normalization follows as in the source, since the fixed denominator is offset by increasing total Taylor degree.

## Exact local valuation law throughout the tower

For multiples of \(N\) with \(n\le J-2\), fix the \(U\)-axis and put \(v=v_p(B)\), allowing infinity. If \(v>b\), the principal \(p^b\) in \(p^bH\) wins and \(v_p(H)=0\) for every \(T\). If \(v\le b\), then \(v<L\). Vary one \(T\)-node, fixing all others. The normalized read \(p^bH/p^v\) is a unit-slope affine map modulo \(p\) with integral higher correction, and is therefore an isometric bijection on \(\mathbb Z_p\). The correction to the principal determinant valuation, conditional on Haar \(T\), is \(v-b+G\), with \(\Pr(G\ge a)=p^{-a}\) for \(a\ge0\). This covers even the double-zero first residue when \(b=1\): there \(v>b\), or \(v=1\) and the product with \(A\) is too small to cancel \(p\), so the unscaled correction is zero. These are local node laws, not counts of integer grids.

## Replay

The replay checks 158,175 near-boundary Taylor replacement weights at 6,353 cutoffs across six primes and three clustering-depth sums, including 33 explicit secondary-Schur ties.

```js
console.log((()=>{
function v(a,p){let z=0;while(a%p===0){a/=p;z++;}return z;}
function val(j,p){
 if(!j)return 0;let a=j-1,c=0,z=0;
 while(a){c=+(2*(a%p)+c>=p);z+=c;a=Math.floor(a/p);}
 return z-v(j,p);
}
function assert(t,a){if(!t)throw Error(a);}
let cases=0,nCases=0,second=0;
for(const p of [3,5,7,11,13,17])for(let L=2;L<=4;L++){
 const e=p===3?1:0,J=p**(2*L+e),N=p**(L+e);
 const S=new Set([1,2,J-2,J-1,J,J+1]);
 for(let i=0;i<320;i++)S.add(1+Math.floor(i*(J-2)/320));
 for(let k of [1,2,3,p-1,p,p+1,p*p,p*p+p]){
  const n=N*k;if(n>=J-2)continue;
  for(let d=-2;d<=2;d++)if(n+d>0)S.add(n+d);
 }
 for(const n of S){
  nCases++;let special=v(n,p)>=L+e&&n<=J,drop=special?v(n,p)-L-e:-1;
  for(let j=Math.max(0,n-5);j<n;j++)for(let i=n;i<=n+4;i++){
   const w=L*(i-j)+val(i,p)-val(j,p);
   if(n===J-1){
    const tie=p!==5&&j===J-2&&i===J;
    assert(tie?w===0:w>0,[p,L,n,i,j,w]);if(tie)second++;
   }else if(n===J+1){
    const tie=j===J-1&&i===J+1;
    assert(tie?w===0:w>0,[p,L,n,i,j,w]);if(tie)second++;
   }else if(j===n-1&&i===n&&special){
    assert(w===-drop,[p,L,n,i,j,w]);
   }else if(special){
    assert(w>=L-drop,[p,L,n,i,j,w]);
   }else assert(w>0,[p,L,n,i,j,w]);
   cases++;
  }
 }
}
return {nCases,cases,second};
})());
```
