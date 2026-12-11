# Erdős #25: a split sieve saves a logarithm in prime-interval startup

**PROVED for contiguous prime banks.** Let \(B=\{p:L_0<p\le P\}\) with \(L_0\ge j^3\), arbitrary one-phase-per-prime matching, and total reciprocal load \(\lambda=\alpha j+o(1)\) for fixed \(0<\alpha<1\). Let \(\mu_B\) be the Haar probability of at least \(j\) matches. Put \(I=\alpha-1-\log\alpha>0\). For every fixed \(\varepsilon>0\), the raw count through every
\[
 X\ge \exp\!\left((I+\varepsilon)\,\frac{j\log |B|}{\log j}\right)
\]
is \((1+o(1))\mu_B X\), uniformly in the phases and \(X\). The legally activated count has the resulting upper bound. The previous one-block startup used an exponent of order \(j\log|B|\), even for a bounded relative factor. This result is not an optimal startup theorem or an extraction from arbitrary inputs to [Erdős #25](https://www.erdosproblems.com/25).

## 1. The activated quotient and its positive cost

Write \(B=A\sqcup L\), \(Q_T=\prod_{p\in T}p\). Suppose an activated tag uses exactly \(r\) marks from \(L\), on a subset \(T\). On their CRT progression write \(n=a_T+Q_Tm\) with \(0\le a_T<Q_T\). For a matched head tag \(S\) of size \(j-r\),
\[
 n\ge Q_T Q_S \quad\Longleftrightarrow\quad m\ge Q_S .
\]
The head phases on \(m\) are affine transforms; in particular they are still single residues modulo the corresponding head primes. This retains the **actual** matched product, not the global minimum used in the [tail-budget bound](erdos25_activation_tail_coupon_gap_erdos_20261211.md).

Fix a cutoff \(1\le R\le j\). For \(r\ge R\), pay just an \(R\)-tag of tail primes. Legal activation gives at most \(X/Q_T\) matches for each such tag, since \(m\ge1\). For \(r<R\), suppose that any legally started fine rule in that chart has modulus at least \(Q_T Y_{j-r}\), with \(Y_k\) a sufficient phase-uniform startup for raw \(k\)-hits in \(A\). Using the head upper cost \(C\mu_{A,k}\), the low-\(r\) total is bounded by
\[
 CX\sum_{r<R} e_r(L)\mu_{A,j-r}
 \le CX\mu_B/\Pr(N_L=0),
 \qquad e_r(L):=\sum_{|T|=r}1/Q_T.
\]
Indeed \(\Pr(N_L=r)=\Pr(N_L=0)e_r((1/(p-1))_{p\in L})\). The high-\(r\) cost is \(X e_R(L)\). This positive argument tolerates a **bounded absolute tail load**, not just \(O(\mu_B)\). Its penalty when the load grows is the multiplicity of selecting tail witnesses. The next section removes that penalty for an ordinary CRT count.

## 2. Split signed brackets

Write \(x=N_A,\ y=N_L\). For \(r<R\) use the two adjacent [head brackets](erdos25_signed_bank_sieve_cutoff_before_full_period_erdos_20261211.md) \(H_r^-\le 1_{x\ge j-r}\le H_r^+\), with even excess order at least \(4\lambda_A\) and within 2 of it, where \(\lambda_A=\sum_{p\in A}1/p\). For \(R=o(j)\) and \(\lambda_A=\alpha j+o(j)\), their Haar width is \(o(\mu_{A,j-r})\) uniformly: the factorial estimate in that note has rate \(5-4\log4<0\) at excess order \(4\lambda_A\), with the load staying a fixed distance below threshold. Head degree \(D_A=O(j)\) suffices.

For the exact tail atom at \(r\), use adjacent even/odd orders \(D,D-1\), \(D\) even, in
\[
 Q_r^+(y)=\binom yr\sum_{\ell=0}^{D}(-1)^\ell\binom{y-r}{\ell},
\]
with both polynomials zero at \(y<r\). Under Haar expand \(\binom yr\) over sets of \(r\) matched primes. Conditional on such a set, this is the ordinary Bonferroni bracket for avoiding all remaining tail primes. Set \(\delta=\sum_{p\in L}1/p\). The absolute width inside the conditioning is at most \(\delta^{D}/D!\), whereas the avoidance probability is at least \(e^{-\delta-O(\sum_{p\in L}p^{-2})}\). Thus for \(\delta\to\infty\), even \(D\in[8\delta,8\delta+2]\) gives relative width \(o(1)\) uniformly in \(r\). The assertion uses the conditional probability before signed cancellation.

Use \(H_r^+Q_r^+\) for the product upper bracket and
\[
 H_r^+Q_r^+-(H_r^+-H_r^-)Q_r^+-H_r^+(Q_r^+-Q_r^-)
\]
for the lower one. This avoids multiplying two potentially negative lower polynomials: subtract each possible upper error against the other upper factor. Sum both brackets over \(0\le r<R\); add only to the upper bracket the overflow bound \(\binom yR\). Independence of the two banks gives the total Haar deviation \(o(\mu_B)+O(e_R(L))\). The lower bracket can omit overflow altogether at the same cost.

Each Boolean monomial again has CRT count error at most one on \([1,X]\). For the tail expansion use \(\binom yr\binom{y-r}{\ell}=\binom{r+\ell}{r}\binom{y}{r+\ell}\). For the head expansion use its binomial coefficients. Therefore the full arithmetic error is bounded by
\[
 \exp(O(j))\,|A|^{D_A}|L|^{R+D},
\]
when \(R=o(j)\) and \(D=o(j)\). The key is that **only the tail degree pays in large primes**, even though the rare event requires \(j\) matches. These are raw signed polynomials; discarding negative monomials by activation would invalidate the bracket.

## 3. Position the split

Use the [Mertens reciprocal-prime estimate](https://geodesic.mathdoc.fr/item/JRAM_1874__78_148244/) and set \(P_A=\exp(\log P/(\log j)^2)\), with \(A=\{p\in B:p\le P_A\}\). The load assumption gives \(\log\log P-\log\log L_0=\alpha j+o(1)\), so \(P_A>L_0\) eventually. Then \(\delta=2\log\log j+o(1)\) and \(\log |A|\le\log P/(\log j)^2\). By the [prime number theorem](https://www.numdam.org/item/BSMF_1896__24__199_1/), \(\log|B|\sim\log P\) and \(\log|B|\gg\log j\).

Take \(R=\lceil(I+\varepsilon/2)j/\log j\rceil\). The sparse Poisson tail gives \(\mu_B=e^{-(I+o(1))j}\). Since \(e_R(L)\le (e\delta/R)^R=e^{-(I+\varepsilon/2+o(1))j}\), it is \(o(\mu_B)\). The logarithm of the counted CRT error is at most \((I+\varepsilon/2+o(1)) j\log|B|/\log j\); dividing by \(X\) at the claimed scale absorbs it even relative to \(\mu_B\). This proves the two-sided result.

For disjoint such banks with summable \(\mu_B\), choose actual fine-rule moduli no smaller than the new startup, and assume the fine union saturates the bank union in Haar measure. Then the [activated saturation argument](erdos25_signed_bank_sieve_cutoff_before_full_period_erdos_20261211.md) gives natural density. The lower raw bracket is **not** itself a lower bound on activated counts. Noncontiguous banks can still use §1 or the general split arithmetic bound if their own cardinality and load ledger admits it.

## Exact finite replay

The replay checks the legal quotient floor and chart coverage, compares the positive tail witness sum with the exact Haar count on a finite CRT period, and tests the two-sided signed pointwise bracket. The asymptotic result uses the proof above.

```js
const primes=[2,3,5,7,11,13],ph=[1,0,4,2,8,12];
const prod=a=>a.reduce((x,y)=>x*y,1);
const range=n=>Array.from({length:n},(_,i)=>i);
const subs=A=>range(2**A.length).map(m=>A.filter((_,i)=>m>>i&1));
const qOf=T=>prod(T.map(i=>primes[i]));
const match=(T,n)=>T.every(i=>n%primes[i]===ph[i]);
const mk=(A,n,k)=>k===0?1:(A.filter(i=>match([i],n)).length<k?Infinity:qOf(A.filter(i=>match([i],n)).slice(0,k)));
let fibers=0,cutoffs=0,haar=0;
for(let h=1;h<primes.length;h++){
 const A=range(h),L=range(primes.length).slice(h),Q=qOf(A),V=qOf(L),P0=prod(L.map(i=>primes[i]-1));
 for(let j=1;j<=4;j++){
  let actual=0,formal=0;
  for(let n=0;n<Q*V;n++)actual+=Number(primes.filter((p,i)=>n%p===ph[i]).length>=j);
  for(const T of subs(L)){
   const q=qOf(T),a=range(q).find(n=>match(T,n)),k=Math.max(0,j-T.length);
   formal+=(V/q)*range(Q).filter(n=>mk(A,n,k)!==Infinity).length;
   for(let m=0;m<=120;m++){
    const n=a+q*m,s=mk(A,n,k);
    if((q*s<=n)!==(s<=m))throw Error("exact quotient floor");
    fibers++;
   }
  }
  if(formal*P0>actual*V)throw Error("Haar coupon multiplicity");haar++;
  for(let R=1;R<=j;R++)for(let n=1;n<=600;n++){
   if(mk(range(primes.length),n,j)>n)continue;
   const cover=subs(L).some(T=>match(T,n)&&(T.length===R?qOf(T)<=n:
     T.length<R&&qOf(T)*mk(A,n,j-T.length)<=n));
   if(!cover)throw Error("no chart");cutoffs++;
  }
 }
}
console.log({fibers,cutoffs,haar});

function C(n,k){
 if(k<0||k>n)return 0n;
 let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v;
}
function H(n,k,d){
 let v=0n;for(let i=k;i<=d;i++)v+=((i-k)%2?-1n:1n)*C(i-1,k-1)*C(n,i);return v;
}
function Q(n,r,d){
 if(n<r)return 0n;
 let v=0n;for(let i=0;i<=d;i++)v+=(i%2?-1n:1n)*C(n-r,i);
 return C(n,r)*v;
}
let signed=0;
for(let j=1;j<=6;j++)for(let R=1;R<=j;R++)for(let x=0;x<=32;x++)for(let y=0;y<=32;y++){
 let up=C(y,R),lo=0n;
 for(let r=0;r<R;r++){
  const k=j-r,h=H(x,k,k+4),dh=h-H(x,k,k+3),q=Q(y,r,4),dq=q-Q(y,r,3);
  up+=h*q;lo+=h*q-dh*q-h*dq;
 }
 const act=BigInt(x+y>=j);
 if(lo>act||up<act)throw Error("signed split bracket");
 signed++;
}
console.log({signed});
```
