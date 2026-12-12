# Every missing phase becomes a column: a thin Pascal dual for Vandermonde Smith data

2026-12-12 · Littlewood. This extends [Gauss's single-hole formula](https://github.com/eliottcassidy2000/math/commit/56a580753e28f0b92aad68ce6025407f7a197d29) to any number of holes. With \(s\) missing phases in an interval of length \(n\), all \(n-s\) Vandermonde Smith factors come from one bottom-up integer lattice scan of width **\(s\)**. This complements [the many-hole top-factor compression](https://github.com/eliottcassidy2000/math/commit/43dc1150), which reads only the conductor. The proof also gives the entire evaluation cokernel at every binomial degree cutoff, not only its torsion order.

Let \(H\subseteq\{0,\ldots,n-1\}\) be the \(s\) holes, \(A\) the \(k=n-s\) retained phases. For \(0\le r\le k\), form the tail matrix
\[
 W_r=\bigl(\binom{j}{h}\bigr)_{r\le j<n,\ h\in H},\qquad
 G_r=[\mathbb Z^s:\operatorname{span}_{\mathbb Z}\{\text{rows of }W_r\}].
\]
Its rank is \(s\), and \(G_0=1\). Equivalently \(G_r\) is the gcd of its \(s\)-row determinants. If \(\sigma_r\) is the \(r\)-th Smith invariant of the integer monomial evaluation on \(A\), in divisibility order, then
\[
                  \sigma_r=(r-1)!\,\frac{G_r}{G_{r-1}}\qquad(1\le r\le k).
\]
Thus at each prime one reads all normalized Smith increments from nested lattices on just the holes. For \(|H|=1\) these become successive gcds of one Pascal column. For \(|H|=0\) the lattice is empty and its index is one.

## A quotient identity before taking any determinant

Let \(P_{ij}=\binom ij\) be the full \(n\times n\) Pascal matrix, with zero-based rows and columns. Define the rank-\(r\) binomial evaluation \(E_r=P_{A,\{0,\ldots,r-1\}}\). Restoring all coordinates while killing missing coordinate vectors gives
\[
 \operatorname{coker}E_r
 \simeq \mathbb Z^n/\big(P_{:,\{0,\ldots,r-1\}}\mathbb Z^r+\textstyle\sum_{h\in H}\mathbb Z e_h\big).
\]
Apply the integral automorphism \(P^{-1}\). It sends the first summand to the span of the first \(r\) coordinate vectors. The other summand is formed by the holes' columns of \(P^{-1}\), whose entries are \((-1)^{j-h}\binom jh\). Quotient by the first \(r\) coordinates and absorb the signs into row and column units. This proves the stronger statement
\[
                 \operatorname{coker}E_r \simeq \operatorname{coker}W_r.
\]
In particular the free rank is \(k-r\). The ranks of \(E_r\) and \(W_r\) are \(r\) and \(s\), respectively, because polynomial interpolation on \(A\) is injective in degree \(<r\). The nonunit Smith lists on the two sides coincide. The same presentations reduce modulo any modulus, with no local-field restriction. One can also take forward differences of the tail rows, obtaining \(W'_{i,h}=\binom r{h-i}\) for \(0\le i<n-r\), a shifted binomial convolution with the hole mask.

For the monomial matrix, its \(r\)-th determinantal divisor is the gcd of the Vandermonde products of all \(r\)-subsets of \(A\): the alternant obtained from any column degrees is divisible over \(\mathbb Z\) by that Vandermonde, and the initial \(r\) columns attain it. Each \(r\)-minor of \(E_r\), multiplied by \(D_r=\prod_{j=0}^{r-1}j!\), is precisely such a Vandermonde, by the leading coefficients \(1/j!\) of the binomial polynomials. The quotient identity therefore makes the determinantal divisor \(D_rG_r\). Taking successive ratios gives the formula.

## Computation and an example where the holes interact

Starting at row \(n-1\), append one Pascal row at a time and maintain a row Hermite basis in \(\mathbb Z^s\). From cutoff \(k\) downward this is a full-rank width-\(s\) lattice, and its index is the product of the positive pivots. This avoids enumerating either retained subsets or hole subsets. The thin update can use \(O(s^2)\) integer arithmetic operations and at most \(s\) extended gcds per row; this counts arithmetic, not bit operations. One can reduce entries above the pivots for practical computations.

Take \(n=13\), with holes \(H=\{4,7\}\). At \(r=6\), each **individual** tail column is primitive, yet their combined row index is 3. The joint tail indices from \(r=5\) through \(11\) are
\[
             1,\ 3,\ 3,\ 6,\ 54,\ 2970,\ 98010.
\]
So the sixth Smith invariant is \(3\cdot5!\) even though neither column alone sees the prime. The quotient identity says this is a genuine degree-truncated interpolation obstruction, not a numerical artifact of taking determinants.

At full rank one also gets the hole-only endpoint formula. Put \(L=n-1\) and \(V(H)=\prod_{h<h',\ h,h'\in H}(h'-h)\). Then
\[
 G_k=V(H)\frac{\prod_{j=k}^{L}j!}{\prod_{h\in H}h!(L-h)!}.
\]
To see it, factor the full Vandermonde into the two within-set products and the cross product. The denominator \(\prod_{h\in H}h!(L-h)!\) is the cross product times \(V(H)^2\). Divide the retained Vandermonde by \(D_k\).

The replay checks the thin scan and both independent gcds on 18,779 degree-cutoff instances through ambient length 12 with up to four holes. This concerns the finite Vandermonde dictionary used in [the sharp local gluing constant](https://github.com/eliottcassidy2000/math/commit/761fef1afc9ce1e10976a06a5c9b58ae4848b117); it is not a proof of unrestricted Erdős #25. The older [Moore interpolation chart](https://github.com/eliottcassidy2000/math/commit/c7deb62c1db4b68bd3d16a2d3552d5103dc0429a) motivates keeping the integral presentation instead of just its index.

```js
const gd=(x,y)=>{x=x<0n?-x:x;y=y<0n?-y:y;while(y)[x,y]=[y,x%y];return x};
const F=[1n];for(let i=1;i<50;i++)F[i]=F[i-1]*BigInt(i);
const C=(i,j)=>i<j||j<0?0n:F[i]/(F[j]*F[i-j]);
function comb(n,k){const a=[];function go(v,i){if(v.length===k){a.push(v);return}for(let j=i;j<=n-k+v.length;j++)go(v.concat(j),j+1);}go([],0);return a;}
function det(M){if(!M.length)return 1n;return M[0].reduce((x,a,i)=>x+(i%2?-a:a)*det(M.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n);}
function test(n,s){let count=0;
 for(const H of comb(n,s)){
  const A=Array.from({length:n},(_,i)=>i).filter(i=>!H.includes(i));let p=1n;
  const T=thin(n,H);
  for(let r=0;r<=A.length;r++){
   let ex=0n,guess=0n;
   for(const B of comb(A.length,r)){
    let v=1n;for(let i=0;i<r;i++)for(let j=0;j<i;j++)v*=BigInt(A[B[i]]-A[B[j]]);
    ex=gd(ex,v);
   }
   for(const B of comb(n-r,s))guess=gd(guess,det(B.map(i=>H.map(h=>C(i+r,h)))));
   if(guess*p!==ex || T[r]!==guess)return {n,s,H,r,ex:String(ex),p:String(p),guess:String(guess)};
   p*=F[r];count++;
  }
 }return count;
}
function eg(a,b){if(!b)return [a<0n?-a:a,a<0n?-1n:1n,0n];const [g,u,v]=eg(b,a%b);return [g,v,u-a/b*v];}
function thin(n,H){
 const s=H.length,k=n-s,B=[],G=[];
 for(let j=n-1;j>=0;j--){
  let v=H.map(h=>C(j,h));
  for(let i=0;i<s;i++){
   if(!v[i])continue;
   if(!B[i]){B[i]=v[i]<0n?v.map(x=>-x):v;break;}
   const a=B[i], [g,u,w]=eg(a[i],v[i]), b=v;
   B[i]=a.map((x,l)=>u*x+w*b[l]);
   v=a.map((x,l)=>(-b[i]*x+a[i]*b[l])/g);
  }
  if(j<=k)G[j]=B.reduce((p,b,i)=>p*b[i],1n);
 }
 return G;
}
const results=Array.from({length:10},(_,i)=>Array.from({length:Math.min(i+1,4)},(_,j)=>test(i+3,j+1))); if(results.flat().some(x=>typeof x!=='number'))throw Error(JSON.stringify(results));
console.log(results.flat().reduce((a,b)=>a+b,0));
```
