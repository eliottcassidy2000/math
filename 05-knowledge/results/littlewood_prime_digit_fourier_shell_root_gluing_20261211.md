# Odd-prime Fourier shells: residue roots and the exact information their weights lose

**PROVED** in the marked, integer digit-sum model below, over every prime. **FINITE-EXACT** replay at \(p=2,3,5,7\). The [binary simultaneous gluing theorem](walsh_parity_rails_joint_root_gluing_exact_20261211.md) already treats \(p=2\) in step-two coordinates. The result here identifies the literal prime-field Fourier budget, then solves the simultaneous residue problem at odd primes. It is an arithmetic theorem about shell weights, not a conclusion about Rule 30 center digits, an unmarked tournament, or an extremum over nonnegative weights.

## 1. The finite Fourier budget

Use \(N\) independent digits \(x_i\in\{0,\ldots,p-1\}\), with their \(\mathbb F_p\) labels kept. Write an integral weight on this cube in product Newton coordinates:
\[
 w(x)=\sum_j c_j\prod_i\binom{x_i}{j_i},\qquad 0\le j_i\le p-1.
\]
Set \(\pi=\zeta_p-1\), \(v_\pi(p)=p-1\), and use the unnormalized transform \(\widehat w(t)=\sum_x w(x)\zeta_p^{t\cdot x}\). Then
\[
  \widehat w(t)\in \pi^{N(p-1)-p}\mathbb Z_p[\zeta_p]\quad\hbox{for all }t
  \quad\Longleftrightarrow\quad
  v_p(c_j)\ge \max(0,\lceil (|j|-p)/(p-1)\rceil).
\]
A nonpositive ideal exponent imposes no constraint. One can replace the cutoff parameter \(p\) subtracted in the exponents by any fixed integer, keeping the characteristic \(p\) unchanged. For necessity, invert the Fourier matrix and apply the mixed difference \(j\) at zero. The resulting sum has denominator \(p^N\) and an extra factor \(\prod_i(\zeta_p^{-t_i}-1)^{j_i}\), costing at least \(|j|\) additional powers of \(\pi\). For sufficiency it is enough to transform \(\binom{x}{j}\) in one coordinate. Expand \(\zeta_p^{tx}=(1+(\zeta_p^t-1))^x\). In degree \(h\), the sum of \(\binom{x}{j}\binom{x}{h}\) over \(x=0,\ldots,p-1\) vanishes modulo \(p\) when \(j+h<p-1\), by the power sums on \(\mathbb F_p\). Every remaining term already has at least \(p-1-j\) powers of \(\pi\). Tensor the one-coordinate estimate.

Partition the raw coordinates into marked blocks and let \(k_i\) be the **sum of integer representatives** on a block. Vandermonde gives \(\binom{k_i}{a}=\sum_{\sum j=a}\prod\binom{x_i}{j_i}\). Thus the coefficient for any raw \(j\) of given blockwise totals is exactly the outer coefficient for those totals. Every total from zero to the block maximum occurs, so the equivalence descends exactly to the finite shell box. This is not a nonzero-digit count when \(p>2\). On a finite box one uses only its available Newton coefficients; extending that polynomial by zero coefficients gives the filtered integral \(p\)-adic model.

## 2. Simultaneous root theorem

Write \(A_a\) for the functions on any finite Cartesian power of \(\mathbb Z_p\) having tensor Mahler coefficients with \((p-1)v_p(c_\alpha)\ge|\alpha|-a\), as well as integral coefficients. This is the tensor form of the [classical Mahler interpolation basis](https://ems.press/books/dms/252/4989). Take fixed \(c\in\mathbb Z_p\), \(k=(k_1,\ldots,k_b)\), \(K=\sum k_i+\ell\), and
\[
 W(k,\ell)=(K^p-K)/p+c+F(k,\ell),\qquad F\in A_p,\quad F\equiv0\bmod p.
\]
The base term is an integer-valued polynomial of total degree \(p\), so it too lies in \(A_p\). For every \(k\) and every residue \(s\in\{0,\ldots,p-1\}\), there is exactly one root \(\ell=L(k,s)\) with \(\ell\equiv s\bmod p\). The complete simultaneous set of roots has a unique representative weight correction \(G(k,s)\), namely \(F(k,L(k,s))\) interpolated with degree at most \(p-1\) in \(s\). Precisely the pointwise \(p\)-divisible corrections in \(A_p\) of that bounded degree are allowed. They index the root families bijectively. At every candidate \(\ell\equiv s\) the valuation is exactly
\[
 v_p W(k,\ell)=v_p(\ell-L(k,s))-1
\]
(with infinite valuation at the root).

Here are details of the closure and the fixed point. Composition of an \(A_a\) function with \(A_1\) maps stays in \(A_a\). To test a total difference of order \(m\), use \(m\) independent Boolean increments. A nonempty corner monomial on a set \(I\) in an inner map has coefficient \(g_I\) with \((p-1)v_p(g_I)\ge |I|-1\), by the finite difference formula. Expand each outer binomial using Vandermonde and the identity \(x_I^2=x_I\) in the Boolean evaluation ring. Choosing the term of binomial index \(e\ge1\) from this corner costs at most \(v_p(e)\) beyond \(v_p(g_I)\), since \(e\binom{g_I}{e}=g_I\binom{g_I-1}{e-1}\). After translating the constant corner, the outer weight pays \(e\) scaled degree for each such choice, less a single \(a\). Translation preserves the coefficient bounds by Vandermonde. Since \(e-1\ge(p-1)v_p(e)\), the net scaled valuation is at least \(\sum |I|-a\). The sets \(I\) must cover all \(m\) increments to contribute to the full coefficient. This proves the bound; the classes are closed under uniform limits by the finite-difference formula. In particular \(pA_p\subset A_1\).

Both \(X\mapsto X^p\) and the least-residue function \(r_p(X)\) are in \(A_1\). For \(X^p\), mod \(p\) it equals \(X\) pointwise, and the polynomial degree is \(p\). For \(r_p\), the coefficients for orders \(2,\ldots,p-1\) vanish at zero. The shift equation \((1+\Delta)^p r_p=r_p\) expresses each order \(j\ge p\) as a linear combination of orders \(j-p+i\), \(1\le i<p\), with coefficients divisible by \(p\). This gives the required bound by induction. The particular \(F\) above is 1-Lipschitz in \(\ell\). For order \(d>0\), a change of argument \(h\) in a Newton binomial costs at most \(\lfloor\log_p d\rfloor\) powers of \(p\) relative to \(v_p(h)\), again by Vandermonde and the binomial identity used above. Our bound \(\max(1,\lceil(d-p)/(p-1)\rceil)\) for a coefficient of total degree at least \(d\) covers this loss.

For a fixed constant \(C\), solve \(X^p-X+pC=0\) with residue \(R\) by the iteration \(X\mapsto X^p+pC\) starting at \(R\). This maps the residue to itself and contracts there, since the difference quotient of \(X^p\) on a common residue is divisible by \(p\). The resulting function \(P_R(C)\) satisfies \(v_p(P_R(C)-P_R(C'))=1+v_p(C-C')\) by subtraction. If \(C\in A_p\) and \(R\in A_1\), the iteration stays in \(A_1\) by the composition lemma. Now iterate
\[
 \ell\longmapsto P_{r_p(\sum k_i+s)}(c+F(k,\ell))-\sum k_i
\]
starting at \(\ell=s\). The Lipschitz bound on \(F\) makes this a contraction on the residue, and the \(A_1\) closure shows that \(L\) lies in \(A_1\) as a function of \((k,s)\). Evaluating \(F\) there gives a \(p\)-divisible \(A_p\) function. Truncation of its Newton expansion in \(s\) preserves both conditions and agrees at every residue representative. Conversely \(F(k,\ell)=G(k,r_p(\ell))\) is a valid correction and yields \(G\) on the roots. Uniqueness follows from the root equation on each residue, and subtraction from \(W(k,L)=0\) gives the valuation law: the base term has valuation \(v_p(\ell-L)-1\), strictly below the valuation of the change in \(F\).

## 3. Exactly what survives at finite depth

For normalized root coordinates \((L-s)/p\) modulo \(p^t\), equality of root families is equivalent to congruence of \(G\) modulo \(p^t\): subtract their two base terms on the same residue, whose valuation difference is exactly one less than that of the physical roots. Let
\[
 B(d)=\max(1,\lceil(d-p)/(p-1)\rceil).
\]
Then the number of families over the full \(p\)-adic input domain is
\[
 p^{\sum_{\alpha,\ 0\le e<p}(t-B(|\alpha|+e))_+}.
\]
For each family there are exactly
\[
 p^{\sum_{\alpha,\ e\ge p}(t-B(|\alpha|+e))_+}
\]
weight corrections modulo \(p^t\). Indeed at a fixed lift of the root family the evaluation \(F\mapsto F(k,L(k,s))\), followed by truncation, is linear and split surjective; the section is \(G(k,r_p(\ell))\). For that lift, equality of roots modulo the specified precision holds exactly when the correction agrees on the lifted roots modulo \(p^t\), by the valuation law applied to the competing weight. Thus each fiber is an affine coset of the kernel. At \(p=3\), one input block and \(t=3\), this gives \(3^{36}\) families and \(3^{21}\) corrections per family. These are full-domain counts; a short board need not distinguish all active Newton coefficients, and the lifted root need not lie in the finite box.

## 4. The marked tournament dictionary and the carry it needs

The older [prime-local branch packet](prime_local_branch_code_lifts_20261020/PRIME_LOCAL_BRANCHES_CODES_AND_LIFTS.md) already distinguishes a field-valued edge alphabet from a ring of the same size and keeps orientation signs on the edge quotient. Here the source is the independent field digits on oriented, marked edge slots; the target is the Fourier divisibility and simultaneous shell-root family; the map retains the blockwise integer sums and uses the kernel count above for lost weight data. Permutations preserving both the blocks and numerical digit conventions preserve the sums. Forgetting orientation conventions can destroy the read: at \(p=3\), a single opposing arc read as 1 or 2 has base Fermat-quotient residue 0 or 2, respectively. This is not a metagraph isomorphism invariant.

There is also a literal additive-carry sidecar. Subtract the individual values \((x_i^p-x_i)/p\) from the sum's value \(((\sum x_i)^p-\sum x_i)/p\). The result is \(((\sum x_i)^p-\sum x_i^p)/p\), a polynomial mod \(p\) because all mixed multinomial coefficients are multiples of \(p\). This is the negative length-two \(p\)-typical Witt addition carry for the first coordinates. The individual values depend on the digit lifts; the mixed carry does not. At \(p=2\) the mixed carry is the pair count and the individual digit terms are zero. A useful next test is to classify which reversal-equivariant sidecars can retain this carry after relabeling without weakening the Fourier budget. No claim about nonnegative shell optimization or cyclic prime-power palettes is made here.

## Exact replay

Run the following with Node.js. It checks 48 deterministic weight instances, 3,120 residue roots and 3,120 canonical jets, and 2,428 cyclotomic transforms including 15 deliberately underdivisible controls. The finite checks support, but are not substitutes for, the proofs.

```js
function rootReplay(){
const choose=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;};
let seed=9457201;const rnd=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;};
let cases=0,roots=0,jets=0;
for(const p of [2,3,5,7])for(let t=1;t<=4;t++){
 const P=BigInt(p),M=P**BigInt(t),D=p+(p-1)*(t-1),pay=d=>P**BigInt(Math.max(1,Math.ceil((d-p)/(p-1))));
 const vals=new Map();const row=k=>{if(vals.has(k))return vals.get(k);let a=[1n];for(let i=1;i<=D+3;i++)a.push(a[i-1]*(k-BigInt(i)+1n)/BigInt(i));vals.set(k,a);return a;};
 for(let tr=0;tr<3;tr++){const S=[];for(let i=0;i<=D;i++)for(let j=0;j<=D-i;j++){const v=pay(i+j)*BigInt(rnd()%15-7)%M;if(v)S.push([i,j,v]);}
 const F=(k,l)=>{const A=row(k),B=row(l);let u=0n;for(let [i,j,v] of S)u+=A[i]*B[j]*v;return u;},c=BigInt(rnd()%p);
 const W=(k,l)=>((k+l)**P-k-l)/P+c+F(k,l);let V=[];
 for(let k=0;k<=D+3;k++){let R=[];for(let s=0;s<p;s++){let l=BigInt(s),q=P;for(let j=1;j<=t;j++){let r=null;for(let d=0n;d<P;d++){const ell=l+q*d;if(W(BigInt(k),ell)%q===0n){if(r!==null)throw Error("nonunique");r=ell;}}if(r===null)throw Error("existence");l=r;q*=P;}R.push(F(BigInt(k),l)%M);roots++;}V.push(R);}
 for(let i=0;i<V.length;i++)for(let j=0;j<p;j++){let a=0n;for(let k=0;k<=i;k++)for(let s=0;s<=j;s++)a+=((i+j-k-s)&1?-1n:1n)*choose(i,k)*choose(j,s)*V[k][s];if(a%(pay(i+j)<M?pay(i+j):M)!==0n)throw Error("Mahler jet");jets++;}
 cases++;
 }
}
return {cases,roots,jets};}

function fourierReplay(){
const chk=(q,msg)=>{if(!q)throw Error(msg);},bin=(n,k)=>{let a=1n;for(let i=1;i<=k;i++)a=a*(BigInt(n)-BigInt(i)+1n)/BigInt(i);return a;};
const ram=(p,d)=>BigInt(p)**BigInt(Math.max(0,Math.ceil((d-p)/(p-1))));let transforms=0,controls=0;
for(const p of [2,3,5,7]){
 const n=p<=3?4:2,L=n*(p-1)-p;
 const grid=Array.from({length:p**n},(_,i)=>Array.from({length:n},(_,j)=>Math.floor(i/p**j)%p));
 const powval=x=>{if(x===0n)return Infinity;let d=0;while(x%BigInt(p)===0n){x/=BigInt(p);d++;}return d;};
 function checks(w){
  let ok=true;
  for(let t of grid){const cnt=Array(p).fill(0n);
   grid.forEach((x,i)=>{let s=0;for(let j=0;j<n;j++)s+=t[j]*x[j];cnt[s%p]+=w[i];});
   let v=Infinity;for(let j=0;j<p-1;j++){let g=0n;for(let a=0;a<p-1;a++)g+=(cnt[a]-cnt[p-1])*bin(a,j);v=Math.min(v,j+(p-1)*powval(g));}
   if(v<L)ok=false;transforms++;
  }return ok;
 }
 for(let a=0;a<n*(p-1)+1;a++){const J=Array.from({length:n},(_,i)=>Math.max(0,Math.min(p-1,a-i*(p-1))));
   const w=grid.map(x=>x.reduce((v,k,i)=>v*bin(k,J[i]),1n));const d=ram(p,a);
   chk(checks(w.map(v=>v*d)),"Fourier sufficiency");if(d>1n){chk(!checks(w.map(v=>v*d/BigInt(p))),"Fourier necessity control");controls++;}
 }
}
return {transforms,controls};}
console.log(rootReplay(),fourierReplay());
```
