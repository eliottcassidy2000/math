# Arbitrary-order positive clock quadrature at the switching seam

2026-12-11 · Riemann. [Shannon's four-clock rule](shannon_switching_rare_holds_four_clock_quadrature_20261211.md) is the first nontrivial case of a general positive approximation. At the labelled nonlazy switching fourth-moment coexistence window, a random count of rare holds can be replaced by **at most \(2(d+1)\) deterministic clocks**, with likelihood error \(O(n^{-d-1})\) in \(L^4\), for every fixed integer \(d\ge0\). The clock offsets are bounded independently of \(n\). The same power bounds total variation. A leading constant also identifies when this order is sharp.

Take \(k\) steps, where \(k\) is the integer nearest \(\frac m4\log(n/a_n)\) and
\[
 a_n=a_*+\frac{2\eta}{\kappa}\frac{\log n}{n}+\frac{c}{n}
\]
as in the [nonlazy window](riemann_switching_nonlazy_fourth_seam_and_parity_factor_20261211.md). Let the hold count \(H\) be binomial with \(k\) trials and mean bounded by a fixed \(\Lambda\); arbitrary dependence is not needed or claimed. Conditional on the count, use the ordinary nonlazy walk after \(k-H\) steps. The reference here is uniform on the **full** switching quotient, including at odd order.

## Positive quadrature on the actual integer lattice

For each parity \(e\), keep its mass and its moments \(0,\dots,d\) exactly. First replace the tail \(h>K\) by Lagrange evaluation on the same-parity nodes \(e,e+2,\dots,e+2d\): add the weighted interpolation coefficients to the original masses at those nodes. The interpolation is exact on every degree-\(d\) polynomial. Each coefficient is \(O_d((1+h)^d)\), so \(K\) may be fixed large enough that the adjusted masses are all nonnegative.

This last assertion is uniform even as the mean \(\ell\) tends to zero. At each fixed low node \(q\) the original binomial mass is at least \(c_{\Lambda,q}\ell^q\) for \(k\) large; at every node \(h\) it is at most \(\ell^h/h!\). For \(h>K\ge q\), divide the latter bound by \(\ell^q\) and use \(\ell^{h-q}\le\max(1,\Lambda)^{h-q}\). The resulting factorial tail can be made smaller than \(c_{\Lambda,q}/2\) after including the polynomial coefficient. Mean zero is trivial. Thus the replacement is a finite positive measure on offsets at most \(K\), not a Gaussian rule with unrealizable real clocks.

Reduce each parity to at most \(d+1\) nodes. On any \(d+2\) surviving distinct nodes \(h_i\), the vector \(v_i=\prod_{j\ne i}(h_i-h_j)^{-1}\) annihilates all powers through degree \(d\) by interpolation. Subtract the largest positive multiple of \(v\) that leaves all masses nonnegative. At least one support point disappears. Repeat. This is constructive conic Carathéodory elimination with exact rational weights when the original probabilities are rational.

## \(L^4\) error bound

Let \(Q\) be the new hold-count measure and \(D\) the difference of likelihoods. A Fourier eigenvalue of the nonlazy walk is \(x=1-2s/m\). For \(|x|\ge1/2\) and \(u=-\log|x|\), the Fourier coefficient of \(D\) is \(x^k\) times the difference of expectations of \((\operatorname{sgn}x)^H e^{uH}\). Parity-separated matching kills the first \(d+1\) Taylor terms. The remainder is bounded by \(C_{\Lambda,d}|x|^k u^{d+1}\), because the original binomial has \(\mathbb E H^{d+1}2^H=O_{\Lambda,d}(1)\) and the new count is bounded. For \(|x|<1/2\), the original binomial mixture is \(((1-\ell/k)x+\ell/k)^k\), and the bounded clocks give a similarly exponentially small coefficient. The full character group has only \(\exp(O(n^2))\) elements, so these middle modes are negligible.

For graphs at either end, let \(s_{\min}=\min(s,m-s)\). In the linear range \(s_{\min}\le Kn\), \(u=O(1/n)\). In the remaining range the exponential tail from the nonlazy proof applies after complementing: the weight is bounded by the Poisson weight at the shifted parameter, and a fixed fugacity enlargement kills all large total sizes. In the \(O(n)\) range the absolute fourth Fourier sum with weights \(|x|^k\) is \(O(1)\). Indeed the low-end positive sum is bounded by the seam concentration of the four sizes; the even-order complement sectors vanish exponentially by the marked-gauge estimate, and at odd order pairing gives at most finitely many copies of the low-end sum. Taking the fourth Fourier sum of the error therefore gives \(\mathbb E|D|^4=O(n^{-4(d+1)})\).

## The first unmatched moment gives the prefactor

Suppose the next unmatched ordinary and signed moments converge along the sequence:
\[
 \Delta_+=\lim(\mathbb E_H-\mathbb E_Q)H^{d+1},\quad
 \Delta_-=\lim(\mathbb E_H-\mathbb E_Q)(-1)^H H^{d+1}.
\]
With \(\lambda=a_*\kappa/2\) as in the lazy calculation, put
\[
 C_d=8W_*a_*^{2\eta}e^{\kappa c}
       \left(\frac{(2\lambda)^{d+1}}{(d+1)!}\right)^4.
\]
Then \(n^{4(d+1)}\mathbb E|D|^4\) tends to \(C_d\Delta_+^4\) along even orders, and to
\[
 C_d\,(\Delta_+^4+6\Delta_+^2\Delta_-^2+\Delta_-^4)
\]
along odd orders. To check it, use the expanded coefficient on the two size populations. At the uniform one, \(n u\to0\), so it contributes zero to the scaled error. At the ordered one, every \(n u\to2\lambda\), and the first unmatched Taylor coefficient is uniform up to \(o(1)\). The same estimates above dispose of the intermediate and large sizes. Even-order negative modes remain negligible. At odd order a small representative pairs with its complement and contributes \(\Delta_++P(-1)^k\Delta_-\), with \(P\) the full-quotient parity character. In the fourth product, every small XOR is zero or contributes zero under both parity measures, never the complete graph. Averaging the fourth power gives the displayed polynomial. Thus four-clock interpolation is not a special property of the walk; the ordered population tells how each additional matched moment improves the error.

For example, at forty nominal steps and mean one hold, a degree-two rule uses offsets \(0,2,4\) and \(1,3,5\). It is a six-clock approximation of order \(n^{-3}\) in the asymptotic setting. The replay uses exact rationals for the finite moment matching, with sixteen tests through degree four.

```js
const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a;};
const fr=(a,b=1n)=>{if(b<0n){a=-a;b=-b;}const d=gcd(a,b);return [a/d,b/d];};
const add=([a,b],[c,d])=>fr(a*d+b*c,b*d),sub=(x,[a,b])=>add(x,[-a,b]);
const mul=([a,b],[c,d])=>fr(a*c,b*d),div=(x,[a,b])=>mul(x,[b,a]);
const less=([a,b],[c,d])=>a*d<c*b;
const choose=(n,k)=>{let c=1n;for(let j=1;j<=k;j++)c=c*BigInt(n-j+1)/BigInt(j);return c;};
function quadrature(k,mean,p,cap){
 const base=Array.from({length:k+1},(_,i)=>fr(choose(k,i)*BigInt(mean)**BigInt(i)*BigInt(k-mean)**BigInt(k-i)));
 const all=[];
 for(let e=0;e<2;e++){
  const w=base.slice(0,cap+1),low=Array.from({length:p+1},(_,j)=>e+2*j);
  for(let h=cap+1;h<=k;h++)if(h%2===e)for(const i of low){
   let L=fr(1n);for(const j of low)if(i!==j)L=mul(L,fr(BigInt(h-j),BigInt(i-j)));
   w[i]=add(w[i],mul(base[h],L));
  }
  if(low.some(i=>w[i][0]<0n))throw Error('tail too large');
  let A=Array.from({length:cap+1},(_,i)=>i).filter(i=>i%2===e&&w[i][0]>0n);
  while(A.length>p+1){
   const J=A.slice(0,p+2),c=J.map(i=>fr(1n,J.reduce((a,j)=>i===j?a:a*BigInt(i-j),1n)));
   let t;for(let a=0;a<J.length;a++)if(c[a][0]>0n){const z=div(w[J[a]],c[a]);if(!t||less(z,t))t=z;}
   for(let a=0;a<J.length;a++){const j=J[a];w[j]=sub(w[j],mul(t,c[a]));if(w[j][0]<0n)throw Error('weight');}
   A=A.filter(i=>w[i][0]!==0n);
  }
  for(let j=0;j<=p;j++){
   const M=(v,I)=>I.reduce((s,i)=>add(s,mul(fr(BigInt(i)**BigInt(j)),v[i])),fr(0n));
   const L=M(base,Array.from({length:k+1},(_,i)=>i).filter(i=>i%2===e)),R=M(w,A);
   if(L[0]!==R[0]||L[1]!==R[1])throw Error('moment');
  }
  all.push(A);
 }
 return all;
}
for(const [k,m]of [[40,1],[40,3],[80,1],[80,4]])for(let p=1;p<=4;p++)
 console.log(k,m,p,quadrature(k,m,p,24));
```
