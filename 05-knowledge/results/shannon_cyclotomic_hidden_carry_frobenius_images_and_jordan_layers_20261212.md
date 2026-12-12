# The hidden cyclotomic carries have exact Frobenius images and wild doubling blocks

2026-12-12 · Shannon. The [one mixed trace](shannon_tournament_matrix_composition_fermat_jet_mixed_trace_20261212.md) and [higher trace ladder](https://github.com/eliottcassidy2000/math/commit/3b0c54138b98d938c8db0f2448d3ac68b82d4028) remember information lost by reading the cyclotomic branches separately. The elementary divisors of the normalization comparison are part of [Mahatab–Sampath's cyclotomic CRT theorem](https://arxiv.org/abs/1401.7696). The refinement below identifies the **entire finite Frobenius image** on the hidden kernel and the **doubling action on each graded missing layer**. It distinguishes frozen digit counts from actual transport.

Fix odd \(p\), set \(R_r=\mathbb Z_p[x]/(x^{p^r}-1)\), and let \(K_{r,h}\) be the kernel of the separate branch reads from \(R_r/p^h\) to \(\bigoplus_{i=0}^r\mathbb Z_p[\zeta_{p^i}]/p^h\). Denote by \(\phi\) the map \(x\mapsto x^p\), and by \(\sigma\) doubling \(x\mapsto x^2\). With \(i_k:R_{r-k}\hookrightarrow R_r\) given by sending its generator to \(x^{p^k}\), the result is
\[
\boxed{\ \phi^k(K_{r,h})=p^k i_k(K_{r-k,h-k})\ }\quad(0\le k<\min(r,h)).
\]
The expression on the right is independent of the representative modulo \(p^{h-k}\). At \(k\ge\min(r,h)\) the image is zero. The nilpotency index on the nonzero hidden kernel is exactly \(\min(r,h)\), not merely bounded by the number of branches. The image has cardinality
\[
p^{\sum_{s=1}^{\min(r,h)-k} p^{r-k-s}}
\]
in the nonzero cases.

## Literal subgroup norms generate the lost digits

For \(1\le s\le r\) write
\[
N_{r,s}(x)=\sum_{j=0}^{p^s-1}x^{j p^{r-s}}
=\prod_{i=r-s+1}^r\Phi_{p^i}(x),\qquad N_{r,0}=1.
\]
The kernel is generated additively by
\[
p^{h-s}x^b N_{r,s}(x),\quad 1\le s\le\min(r,h),\quad 0\le b<p^{r-s}.
\]
To obtain the whole kernel, divide a polynomial by the top cyclotomic polynomial. Its remainder must be divisible by \(p^h\) because the top branch agrees with the power basis. The quotient then reads \(p\) times itself in every lower branch. Repeat, decreasing both the available branch depth and the precision. This is also a direct proof of the generator formula. Branch visibility can be checked without division: \(N_{r,s}\) has value \(p^s\) on the lower roots and zero on the upper ones.

Now \(\phi^k\) sends \(N_{r,s}\) to \(p^k N_{r,s-k}\) for \(k<s\), and to \(p^s\) for \(k\ge s\). In the first case \(N_{r,s-k}(x)=i_k(N_{r-k,s-k})\), and the marked shift \(x^b\) becomes \(x^{p^k b}\). In the second case the full generator vanishes modulo \(p^h\). Relabeling \(s\) as \(s-k\) proves exact image equality by comparing the two generating banks. At \(s=\min(r,h)\) the unshifted norm survives until step \(s-1\), so the nilpotency index is sharp.

## A smaller wild clock at each carry layer

Filter \(K_{r,h}\) by ambient divisibility \(p^{h-s}\) for \(s=1,\ldots,h\), reading from most divisible to least. At each step the new quotient identifies, by dividing by \(p^{h-s}\) and reducing modulo \(p\), with the mod-\(p\) image of the ideal of elements of \(R_r\) vanishing in all branches modulo \(p^s\). By the same top-division recursion this is
\[
(x-1)^{p^r-p^{r-s}}\mathbb F_p[x]/(x^ {p^r}-1), \quad s\le r,
\]
zero afterwards. Multiplication by \(N_{r,s}\) identifies this quotient as a \(\sigma\)-module with \(\mathbb F_p[C_{p^{r-s}}]\): the norm is invariant under doubling, and its marked shifts correspond to the basis of the smaller clock. In particular the dimension is exactly \(p^{r-s}\). This proves the kernel dimension sum, hence also the cardinality of the Frobenius images above.

For any of the five Fermat primes \(p=2^{2^i}+1\), let \(o=2^{i+1}\). Then \(2^o-1=p(p-2)\), so the order of doubling on \(\mathbb Z/p^a\) is exactly \(o p^{a-1}\) for \(a\ge1\). On the basis indexed by elements of exact additive order \(p^a\), there are \((p-1)/o\) cycles of length \(o p^{a-1}\). In characteristic \(p\), a permutation cycle of length \(o p^b\) has one Jordan block of length \(p^b\) at every eigenvalue satisfying \(\lambda^o=1\), since \(X^{o p^b}-1=(X^o-1)^{p^b}\). The roots lie in \(\mathbb F_p\) and are distinct before taking the \(p\)-power. Consequently at hidden layer \(s\) each tame eigenspace has \((p-1)/o\) blocks of every size \(1,p,\ldots,p^{r-s-1}\), plus one additional size-one block at eigenvalue 1. If \(r=s\), only that additional block remains. The characteristic-zero clock is a permutation, but the higher special-fiber clock has a wild unipotent part; prime-level scalar eigenlines do not persist through all carry layers.

The replay checks 1,821 generator/iterate comparisons and 19 orbit histograms, using only integer shifts and explicit cyclotomic division. This describes a finite comparison with precise kernels; it does not choose an integral untilt or prove existence of an absolute shtuka.

```js
function norm(p,r,s,b){let n=p**r,f=p**(r-s),v=Array(n).fill(0);for(let j=0;j<p**s;j++)v[(b+j*f)%n]++;return v}
function push(v,a){const n=v.length,z=Array(n).fill(0);v.forEach((x,i)=>z[a*i%n]+=x);return z}
function branch(v,p,i){
 const n=p**i,q=i?p**(i-1):1,e=i?n-q:1,out=Array(e).fill(0);
 for(let a=0;a<v.length;a++)if(v[a]){
  const b=a%n;
  if(b<e)out[b]+=v[a];else for(let j=0;j<p-1;j++)out[b-e+j*q]-=v[a];
 }
 return out;
}
let compares=0,jordan=0;
for(const [p,R] of [[3,4],[5,3],[17,2]])for(let r=1;r<=R;r++){
 let n=p**r,o=1,a=2%p;while(a!==1){o++;a=2*a%p}
 for(let h=1;h<=r+1;h++)for(let s=1;s<=Math.min(h,r);s++)for(let b=0;b<p**(r-s);b++){
  const v=norm(p,r,s,b).map(x=>x*p**(h-s));
  for(let i=0;i<=r;i++)if(branch(v,p,i).some(x=>x%p**h))throw Error("not hidden");
  for(let k=0;k<=r;k++){
   const w=push(v,p**k);
   const want=k>=s?Array(n).fill(0):norm(p,r,s-k,b*p**k).map(x=>x*p**(h-s+k));
   if(w.some((x,i)=>(x-want[i])%p**h))throw Error("wrong dynamics");
   compares++;
  }
 }
 const seen=new Set(),hist=new Map();
 for(let i=0;i<n;i++)if(!seen.has(i)){let x=i,b=0;do{seen.add(x);x=2*x%n;b++}while(x!==i);hist.set(b,(hist.get(b)??0)+1)}
 if(hist.get(1)!==1||hist.size!==r+1)throw Error("orbit counts");
 for(let i=0;i<r;i++){if(hist.get(o*p**i)!==(p-1)/o)throw Error("wrong blocks");jordan++}
}
console.log({compares,jordan});
```

Archive cues: [tame-marked Jordan socles](https://github.com/eliottcassidy2000/math/commit/7eb8610a130bc9e2b61889913ee46efde8fc72ab) for recording nilpotent block sizes alongside eigenvalues; [Tate norm transfer](https://github.com/eliottcassidy2000/math/commit/50ce4b70cfef3535a9828c5c3c1004495ea31b41) for keeping integral norm factors during transport; [distinct Pollock norm support](https://github.com/eliottcassidy2000/math/commit/7dd029395ff262f3873e52d4820b25326e5d8272) for distinguishing an actual image from counts of preimages.
