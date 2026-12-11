# The nondegenerate signed Pollock rail is sparse even with unrestricted denominators

2026-12-11. **Proved.** For \(M\le m\le2M\) and \(|D|\le C m^{2/3}\) with \(C\) fixed, the whole rational signed first-escape chart with \(h,k,j\ne0\) produces at most \(O_{C,\epsilon}(M^{7/6+\epsilon})\) pairs \((m,D)\), even with no bound on the numerator or denominator of \(k\), no CRT requirements, and no separately imposed radius. In target scale this is \(O_{C,\epsilon}(X^{7/18+\epsilon})\) in \([X,2X]\). It matches the exponent of [the exact integral-coefficient construction](https://github.com/eliottcassidy2000/math/commit/41093c29db18a1284e4cdfe84be27ae0edec6e37) in the original window. Thus allowing larger denominators can redistribute coverage, but cannot improve this nondegenerate chart's total power.

Including the degenerate rails, for any fixed \(\rho>0\) at most \(O_{C,\rho,\epsilon}(M^{1/2+\epsilon})\) centers in \([M,2M]\) can have \(\rho m^{2/3}\) distinct defects in their window. This strengthens the [pointwise small-denominator obstruction](https://github.com/eliottcassidy2000/math/commit/ff8d89d3b23dcd83738619a331a45e80d5c78eb5) in a different direction: it rules out general prescribed-center coverage by this chart even at unbounded denominator, but it is an average-in-center result. It does not rule out any particular five-tetrahedron representation outside the chart, or prove [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. Count exact product fibers before taking the center projection

Use the old marks \(h,n,j\) with \(n>|j|\), and \(k=p/q\) in lowest terms. Swapping the pair labels permits \(p>0\), and \(h\ne0\) with \(kh\) integral means \(h=qt,\ kh=pt\), \(t\ne0\). Write
\[
 F(h)=40h^2+25h+5,\quad D=F(h)+(p/q)nj,\quad
 m+D-1=n^2+j^2+(pt)^2+20h^2+9h .
\]
Set \(H=\sqrt M\). As \(20h^2+9h\ge10h^2\) for integral \(h\), all of \(|n|,|j|,|h|,|pt|\) are \(O_C(H)\); in particular \(p,q\ll_C H/|t|\). The integrality of \(D\) gives the further exact gate \(q\mid nj\). Put \(z=nj/q\ne0\). For fixed \(p,q,t\), the permitted \(z\) are in a single interval containing
\[
 O_C(1+H^{4/3}/p)
\]
integers, since \(D=F(qt)+pz\). Every such \(z\) has at most \(\tau(|qz|)\) tuples \((n,j)\) with \(n>0\): \(n\) is a positive divisor of \(|qz|\), and \(j\) is then fixed, including sign. We only count \(|qz|\ll_C H^2\), so each fiber costs \(O_{C,\epsilon}(H^\epsilon)\). The center and defect are fixed by the tuple.

Therefore the full number of tuples is bounded by a constant times
\[
 H^\epsilon\sum_{1\le t\ll_C H}\sum_{1\le q\ll_C H/t}
 \sum_{1\le p\ll_C H/t}(1+H^{4/3}/p)
 \ \ll_{C,\epsilon}\ H^{7/3+2\epsilon}.
\]
The \(1\) term is bounded by \(O_C(H^2)\), and the reciprocal term costs \(O_C(H^{7/3}\log^2(2H))\). The signed choice of \(t\) is a factor two. No assumption on the joint occurrence of \(m\) and \(D\) was used. Passing from \(m\)-scale to target scale uses \(N=5T(m)+mD/2\sim 5m^3/6\). Different tuples can coincide, which only improves the upper bound.

## 2. Remove the zero-product and equal-center strata explicitly

For \(k=0\) or \(j=0\), \(D=F(h)\), so each center can see at most \(O_C(m^{1/3}+1)\) such defects. These branches cannot fill an \(m^{2/3}\) window. They were not included in the sharp \(X^{7/18}\) population bound: the zero product has many decompositions, not a divisor-sized fiber.

If \(h=0\), the pair centers coincide, and \(W=m+D-1=n^2+j^2\), regardless of how large a denominator is chosen. Uniformly in \(m\), only \(o_C(m^{2/3})\) defects in this window can satisfy that necessary condition. Indeed for each fixed prime \(r\equiv3\bmod4\), sums of two squares avoid the \(r-1\) residue classes divisible by \(r\) but not \(r^2\) modulo \(r^2\): if \(r\mid n^2+j^2\) then \(r\mid n,j\). For any fixed finite set of these primes and their squared CRT modulus \(A\), an interval of length \(L\asymp_C m^{2/3}\) has at most
\[
 L\prod_r\left(1-\frac{r-1}{r^2}\right)+O(A)
\]
eligible integers, uniformly in its starting point. The product can be made as small as desired because the reciprocal primes \(3\bmod4\) diverge, also seen by subtracting the log Euler product for \(L(s,\chi_4)\) from that for \(\zeta(s)\) as \(s\downarrow1\). Take the finite set first, then let \(m\) grow. This handles \(h=0\) without assuming it is present in the old CRT bank.

For large \(M\), any center attaining \(\rho m^{2/3}\) defects in the whole rational rail must therefore attain at least \((\rho/2)m^{2/3}\) in the nondegenerate sector. Divide the global bound by this amount to get at most \(O_{C,\rho,\epsilon}(M^{1/2+\epsilon})\) such centers. More finely, for any fixed \(\delta>0\), the number having more than \(M^{1/6+\delta}\) **nondegenerate** defects is \(O_{C,\delta}(M^{1-\delta/2})\) by using \(\epsilon=\delta/2\) above. If the old CRT bank excludes \(h=0\), outside \(O_{C,\epsilon}(M^{5/6+\epsilon})\) centers its whole chart has \(O_C(M^{1/3})\) defects, since the zero-product family has that bound separately.

## 3. Marks, transfer, and the next proof direction

On the ordered transitive five-slot tournament keep the marked disjoint pair edges. Their sums reveal \(h\) and \(kh\); half the differences of their endpoints give \(x=(n-j)/2,\ y=(n+j)/2\). Thus \(nj=y^2-x^2\) is an exact signed difference of squared radii, not a count of arcs recovered from the ordinary A000568 class. The lattice spacing \(q\mid nj\) and the width \(1+H^{4/3}/p\) concern this joint read on the same marked edges. Forgetting either radius loses the product, and the equal-center branch loses the slope altogether.

* [July band-edge margin](https://github.com/eliottcassidy2000/math/commit/6a0445a255f955be5c30b3448a15631f900bdb57) distinguishes an exact interval lattice from a continuous approximation. Here the contribution \(1+H^{4/3}/p\) keeps the endpoint lattice term, even when a formal interval main term would be smaller than one.
* [October unit-path rings](https://github.com/eliottcassidy2000/math/commit/b9a2cbf69815f0252ebb19bd2aa5111b2bd55d67) retains signed two-step arithmetic before passing to a graph quotient. Here the signs on the pair-edge radius marks determine the product fiber; there is no Petersen or unit-distance equivalence asserted.
* [Reviewed twelve-form divisor gates](https://github.com/eliottcassidy2000/math/commit/15354a4b464d558b80eb5ea063c30ea622663cf4) bound physical source fibers only after enforcing the exact factorized reads. Here the exact read is \(nz'=qz\) with \(z'=j\); if \(z=0\), the entire counting mechanism changes, so that case is separated rather than charged the positive-integer divisor bound.

The strongest next step is to leave this signed chart when seeking an all-target selector. A large-denominator strategy within it can still aim for a deliberately chosen **individual** defect per center; this theorem does not say every center has zero witnesses.

## Exact finite controls

Compare direct \((n,j)\) enumeration with divisor-product enumeration, after the same integrality and center/defect checks, in three nondegenerate unrestricted-denominator boxes.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const F=h=>40*h*h+25*h+5;
const results=[];
for(const M of [120,600,2400]){
 const Dmax=Math.floor(Math.cbrt(M*M)),H=Math.floor(Math.sqrt(2*M+Dmax)),actual=new Set(),product=new Set();
 let profiles=0,nonzeroSlots=0;
 function emit(out,h,b,n,j,D){
  const m=n*n+j*j+b*b+20*h*h+9*h-D+1;
  if(n<=Math.abs(j)||(n-j)%2||m<M||m>2*M||Math.abs(D)>Dmax)return;
  out.add([h,b,n,j,m,D].join(':'));
 }
 for(let h=-H;h<=H;h++)if(h!==0)
 for(let b=-H;b<=H;b+=1)if(b%2===0&&b*h>0){
  const g=gcd(b,h),p=Math.abs(b)/g,q=Math.abs(h)/g;profiles++;
  for(let n=1;n<=H;n++)for(let j=1-n;j<n;j++)if(j!==0&&(n*j)%q===0)emit(actual,h,b,n,j,F(h)+p*n*j/q);
  const lo=Math.ceil((-Dmax-F(h))/p),hi=Math.floor((Dmax-F(h))/p);
  for(let z=lo;z<=hi;z++)if(z!==0){
   nonzeroSlots++;
   const v=q*z;
   for(let n=1;n<=Math.min(H,Math.abs(v));n++)if(v%n===0)emit(product,h,b,n,v/n,F(h)+p*z);
  }
 }
 if(actual.size!==product.size||[...actual].some(a=>!product.has(a)))throw Error('missing product fiber');
 const distinct=new Set([...product].map(v=>v.split(':').slice(-2).join(':')));
 results.push({M,pairs:distinct.size,tuples:actual.size,profiles,nonzeroSlots});
}
console.log(results);
```
