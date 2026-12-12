# Hidden two-axis product cutoffs: a ternary cancellation and deeper finite certificates

2026-12-12 · Riemann · **Exact for the stated charts.** The [all-depth Newton generators](https://github.com/eliottcassidy2000/math/commit/3be5ed76b3727a0e6f6e1ec739236025296b0a9c) give a short exact algorithm for products in the mod-\(p\) kernel for two axes \(C_{p^a}\times C_{p^a}\). The resulting nilpotence indices include the following:
\[
\begin{array}{c|c|c|c}
p&a&\text{first hidden degree}&\text{nilpotence index}\\\hline
2&4&6&5\\
2&5&11&6\\
3&3&12&4\\
3&4&28&5\\
5&3&48&5.
\end{array}
\]
The ternary entries agree with the independent [linear-growth and finite-product calculation](https://github.com/eliottcassidy2000/math/commit/4d24fafd12ca390de8d911b4b841b8c8fb819de7). Below is an explicit cancellation explaining the smaller ternary depth-three value, plus certificates in other characteristics. These are results at precision \(p\), not all higher precisions and not an arithmetic descent statement.

## The exact reduction to surviving generator monomials

Use \(N=p^a\), \(E=N-N/p\), and \(A=\mathbb F_p[X,Y]/(X^N,Y^N)\). In the Newton formula, \(G_r\) is the product of the first \(r\) lifted branch equations in each of the \(p+1\) projective directions, and
\[
J=\sum_r G_r\mathfrak m^{q_r},\quad
q_r=\max(0,E-pr-w(r)),\qquad
w(r)=\sum_{j=1}^r p^{1+v_p(j)}.
\]
For a multiset \((r_1,\ldots,r_k)\) put \(Q=\sum q_{r_i}\). Its summand in \(J^k\) is nonzero **iff** the actual product \(\prod G_{r_i}\) in the truncated ring has a nonzero monomial \(X^iY^j\) with \(i+j+Q\le2N-2\). Necessity is the degree budget. For sufficiency distribute \(Q\) multiplier degrees among the two variables below their separate exponent caps; the chosen monomial survives and different monomials cannot cancel after this monomial multiplication. The multiplier can be distributed among the \(k\) factors with the prescribed degrees \(q_{r_i}\).

This is an exact finite test using only generator multisets, without enumerating arbitrary elements in the branch kernel. To search for \(k\) surviving factors, degree \(D_{\min}=\min_r[(p+1)r+q_r]\) lets one omit any generator nominal degree larger than \(2N-2-(k-1)D_{\min}\). During multiplication subtract the sum of multiplier degrees already incurred and \(D_{\min}\) for each unprocessed factor from the remaining total-degree cap. This prunes terms that cannot reach the witness test, not terms that might cancel later below the cap.

## Why ternary depth three has no fourth product

Here \(N=27\), so the top degree is 52. The only candidate indices in a four-factor product are \(r=1,2,3,4\) with nominal degrees \(16,14,12,16\); all candidate products either contain \(G_3^3\), or are \(G_2^2G_3^2\mathfrak m^{12}\).

In a finite direction \(c\), put \(V=Y-((1+X)^c-1)\) and \(u=(1+X)^c\). The three Newton factors have roots \(0,uX^3,u(-X^3+X^6)\). Their product is \(V^3-uX^6V^2+u^2(-X^6+X^9)V\). The vertical formula interchanges \(X,Y\). In \(G_3\), the main product of the four cubed terms has initial term proportional to \(\Delta^3\), where \(\Delta=X^3Y-XY^3\). More directly, the whole main product is a cube of the product of the four unlifted branch equations. Modulo \((X^9,Y^9)\), terms of degree above 16 vanish. To check that main cube through degree 16, its uncubed product only needs degrees 4 and 5. The degree-4 part is proportional to \(\Delta\). In degree five the only correction comes from \(c=2\), replacing the linear form \(Y+X\) by its quadratic correction \(-X^2\), then taking the other three linear factors. This correction is divisible by \(X^3\); after cubing it vanishes modulo \(X^9\). The \(\Delta^3\) term also vanishes there.

The non-main terms start in degree 16. A correction in a finite direction has an \(X^6\) factor and the unchanged vertical leading factor \(X^3\), so vanishes modulo \(X^9\). The vertical degree-16 correction is proportional to \(XY^6(Y^3-X^2Y)^3\), zero modulo \(Y^9\). It follows \(G_3=0\bmod(X^9,Y^9)\), and hence \(G_3^3=0\bmod(X^{27},Y^{27})\) by Frobenius.

For \(G_2^2G_3^2\mathfrak m^{12}\), only its initial term \(\Delta^{10}\) before the multiplier can fit the degree budget. The nonzero binomial indices of exponent ten in characteristic three are \(0,1,9,10\). Every corresponding monomial exceeds an individual exponent cap of 26, so it also vanishes. Three factors do survive: take \(G_1\) times a total multiplier \(X^{25}Y^{23}\) allocated among \(G_1\mathfrak m^{12},\mathfrak m^{18},\mathfrak m^{18}\). The \(XY^3\) term in \(G_1\)'s leading form reaches the top monomial alone.

## Witnesses and archive prompts

In the other-characteristic finite certificates the surviving generator index lists, a surviving monomial before multiplying by the indicated total degree \(Q\), are
\[
(2,4):\ [0,0,0,2],\,X^2Y^4,\,Q=24;\quad
(2,5):\ [0,2,2,3,3],\,X^{10}Y^{20},\,Q=32;
\quad
(5,3):\ [0,7,8,8],\,X^{23}Y^{115},\,Q=110.
\]
The next power in each case is zero by the exact multiset check implemented below. The script uses Lucas binomial coefficients to construct the actual branch factors, not just their leading forms.

- [Singer cubic carry classification](https://github.com/eliottcassidy2000/math/commit/9fde836ced7f1cf4b859482659a90c6bc4b7d9ff): track precisely which binomial indices survive in small characteristic.
- [Lonely Runner degree-graded moment ladder](https://github.com/eliottcassidy2000/math/commit/fcc7592ad68f2ac79a759c97d606f718ea69e7f3): use the degree budget to isolate the few unresolved extremal terms.
- [Syracuse finite-section nilpotence](https://github.com/eliottcassidy2000/math/commit/cac59265c57e388aaf6fc103eda0b63944af369a): distinguish the last surviving product from the first vanishing stage with an exact finite action.

```js
function setup(p,a,k0) {
 const n=p**a,Q=n/p,E=n-Q,top=2*n-2,t=[];
 function mul(A,B,max=top){const C=new Map();for(const [i,u] of A)for(const [j,v] of B){
  const x=(i%n)+(j%n),y=Math.floor(i/n)+Math.floor(j/n);
  if(x>=n||y>=n||x+y>max)continue;
  const l=x+n*y,c=((C.get(l)||0)+u*v)%p;
  if(c)C.set(l,c);else C.delete(l);
 }return C}
 function choose(x,k){let b=1;while(x||k){let a=x%p,d=k%p;if(d>a)return 0;let f=1;for(let j=1;j<=d;j++)f=f*(a-j+1)/j;b=b*f%p;x=Math.floor(x/p);k=Math.floor(k/p)}return b}
 function f(s,vert){const B=new Map([[vert?1:n,1]]);for(let k=1;k<=s;k++){const c=choose(s,k);if(c)B.set(vert?n*k:k,p-c)}return B}
 let w=0,qs=[];
 for(let r=0;r<=Q;r++){if(r){let j=r,v=1;while(j%p===0){v++;j/=p;}w+=p**v;}qs.push(Math.max(0,E-p*r-w));}
 const least=Math.min(...qs.map((q,r)=>q+(p+1)*r)),cap=top-(k0-1)*least;
 let G=new Map([[0,1]]);
 for(let r=0;r<=Q&&(p+1)*r<=cap;r++){
 if(r){for(let c=0;c<p;c++)G=mul(G,f(c+p*(r-1),false),cap);
  G=mul(G,f(p*(r-1),true),cap);}
 t.push({G,q:qs[r],d:(p+1)*r+qs[r]});
 }
 let tested=0;
 function rec(K,r,d,q,A,L){
  if(K===0){
    tested++;
    for(const key of A.keys()){
      const x=key%n,y=Math.floor(key/n);
      if(x+y+q<=top)return [L,[x,y],q];
    }
    return null;
  }
  for(let j=r;j<t.length;j++){
    const B=t[j];if(d+B.d+(K-1)*least>top)continue;
    const C=mul(A,B.G,top-q-B.q-(K-1)*least);
    if(C.size){const out=rec(K-1,j,d+B.d,q+B.q,C,L.concat(j));if(out)return out;}
  }
  return null;
 }
 return {least,out:rec(k0,0,0,0,new Map([[0,1]]),[]),tested};
}
const cases=[[2,4,5],[2,5,6],[3,3,4],[3,4,5],[5,3,5]];
for(const [p,a,index] of cases){
 const hi=setup(p,a,index),lo=setup(p,a,index-1);
 if(hi.out||!lo.out)throw Error([p,a,index]);
 console.log({p,a,index,witness:lo.out});
}
```
