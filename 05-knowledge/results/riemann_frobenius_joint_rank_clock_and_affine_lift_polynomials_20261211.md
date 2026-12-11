# Joint Frobenius clocks at every rank, including affine-lift visibility

2026-12-11 · Riemann. Extends the [rank-two joint clock result](kaczynski_singer_exact_projective_clock_rigidity_20261211.md) in the **jointly relative-Frobenius-stable** family. This does not count the fixed charts at strides outside that family. The distinction between fixed and first return remains essential.

Let \(F:x\mapsto x^p\), \(q=p^k\), \(T=F^k\) on \(L=\mathbb F_{q^m}\). A chart here is an \(\mathbb F_q\)-linear subspace \(W\) containing \(1\). Its rank is \(\dim_{\mathbb F_q}W\), and it has full relative degree if some member has degree \(m\) over \(\mathbb F_q\). Assume \(TW=W\). Its first clock divides \(k\).

## A two-divisor polynomial

For \(b\mid m,\ d\mid k\), write \(b=p^j b_0\) with \(p\nmid b_0\), and \(H=p^j\). Form the polynomial
\[
C_{b,d}(z)=(z+\cdots+z^H)
 \prod_{\substack{I\text{ a }p^d\text{-orbit on }\mathbb Z/b_0\\I\ne\{0\}}}
       (1+z^{|I|}+\cdots+z^{H|I|}).
\]
Then the number of full-degree rank \(r\) charts with first clock \(e\mid k\) is
\[
[z^r]\sum_{b\mid m}\sum_{d\mid e}\mu(m/b)\mu(e/d) C_{b,d}(z).
\]
For the subcount that admits an affine hyperplane through \(1\), avoiding \(0\) and sharing the clock, replace the initial factor \(z+\cdots+z^H\) by **\(z\)**. Each chart in the subcount has exactly one such lift that is \(T\)-stable. We do not assert uniqueness among lifts not required to share the clock. In either count, for each divisor \(s\mid b_0,\ s>1\), one can group the product as \(\varphi(s)/\operatorname{ord}_s(p^d)\) identical factors of orbit size \(\operatorname{ord}_s(p^d)\).

**Why it works.** By the normal-basis theorem, \(T\) is cyclic on \(L\), and on each subfield \(\mathbb F_{q^b}\) its minimal polynomial is \(X^b-1\). Each invariant subspace is the kernel of a unique monic divisor \(g\) of that polynomial, with rank \(\deg g\). This follows from the ideals of \(\mathbb F_q[X]/(X^b-1)\); the same description also makes the restricted operator on \(W\) cyclic. Containing \(1\) says \(X-1\mid g\). Acting by \(F^d\) applies \(p^d\)-Frobenius to the coefficients of \(g\). Thus \(F^dW=W\) iff the coefficients lie in \(\mathbb F_{p^d}\), equivalently the root multiplicities are constant on the indicated orbits. This works even when \(X^b-1\) does not split over \(\mathbb F_q\). A cyclic generator of \(W\) has the same relative period as the order of \(T|_W\), so the least subfield containing the chart coincides with the degree of a point on it. The two Möbius inversions now cost nothing beyond counting ranks.

For the affine count, write the hyperplane uniquely as \(\lambda=1\) with \(\lambda(1)=1\). A \(T\)-stable lift requires \(\lambda\) to vanish on \((T-1)W\). Since \(T|_W\) is cyclic, the quotient is one-dimensional and the mark survives exactly when the multiplicity of \(X-1\) in \(g\) is one. In that case the normalized functional is unique. All Frobenius powers commute with \(T\) and fix \(1\), so the lift inherits every chart symmetry; conversely its linear span is \(W\), so no new clock appears. The lift retains a point of full relative degree by translating a cyclic generator by an element of \(\mathbb F_q\). This is the one-dimensional-quotient specialization of the general mark-survival criterion discussed in Slack. It is not a count of multiplicative primitive points or of absolute-degree points.

## The pentagon and its doubled version

If \(m=\ell\) is prime and \(p\) is primitive mod \(\ell\), the \(\ell-1\) nontrivial roots form one cyclic word. For \(1<r<\ell\), exact clock \(e\mid\ell-1\), with \(e\mid k\), exists iff \((\ell-1)/e\) divides \(r-1\). A nonconstant binary word with its ones in a single run gives the first period \(e\) on the length-\(e\) quotient; necessity follows from repeated copies. The full chart has clock 1. Thus at \(p=2\) the triangle's two nonzero labels give a rank-two clock-2 pair; the pentagon's four nonzero labels give four rank-two charts at clock 4, while rank three also has the two opposite pairs at clock 2.

More generally let \(m=H\ell\), \(H=p^a>1\), with \(p\) still primitive mod \(\ell\), and put \(D=(\ell-1)/e\). A chart of rank \(r\) and clock \(e\mid\gcd(k,\ell-1)\) exists exactly when there are integers \(h,s\) with
\[
r=h+Ds,\quad 1\le h\le H,\quad 1\le s\le eH,\quad
(h>H/p\ \text{or}\ s>H/p),
\]
and with \(s<eH\) if \(e>1\). For a lift additionally impose \(h=1\). Here \(h\) is the height at character zero and \(s\) is the sum of the \(e\) remaining quotient heights. Full wild degree requires a height exceeding \(H/p\); full tame degree requires a nonzero other height. To prove sufficiency, pack the quotient heights greedily as copies of \(H\), the remainder, and zeros. This maximizes the largest height permitted by \(s\) and gives a nonconstant word with one cyclic ascent whenever \(0<s<eH\) and \(e>1\). Any word with one cyclic ascent has full period.

For \(p=2,k=4,m=10\), the complete rank-six first-clock counts are **1, 2, 32** at clocks **1, 2, 4**. The corresponding shared-clock-affine counts are **0, 0, 16**. So the first two clocks survive projectively but disappear on requiring a lift of the marked direction. In rank five the two clock-2 charts both lift: this is rank and mark geometry, not a uniform wild obstruction.

The cyclic-code model behind the proof is standard (see the [primary work on invariant subspaces and additive polynomials](https://arxiv.org/abs/1912.00212)). The two inversions here track both the extension degree and the orbit length; the protected initial factor separately records survival of the exact mark. The cyclic-word argument is the elementary orbit-incidence counterpart of quotienting a cyclic Walsh scheduling bank: passing an orbit-length divisibility check does not by itself show that a first clock or a marked lift exists.

## Replay

The first routine evaluates both inversions by successive divisor subtraction. On split inputs it independently enumerates all allowed root heights and reads their clocks and least subfields directly. To count lifts, change the upper limit of the initialization to 1 and cap the height of character zero at 1 in the independent enumeration. These are Number counts for the small examples; use BigInt coefficients for large inputs.

```js
function census(p,k,m) {
 const check=(x,y)=>{if(x!==y) throw [p,k,m,x,y]};
 const div=n=>Array.from({length:n},(_,i)=>i+1).filter(i=>n%i===0);
 let n=m,H=1; while(n%p===0){n/=p;H*=p}
 const ds=div(k), bs=div(m), N={};
 for(const d of ds) {
  let pd=1; for(let i=0;i<d;i++)pd=pd*p%n;
  const cycles=[],vis=new Set;
  for(let j=1;j<n;j++) if(!vis.has(j)){
   let j1=j,c=[];do{vis.add(j1);c.push(j1);j1=j1*pd%n}while(j1!==j)
   cycles.push(c);
  }
  // fixed by F^d: exact degree m via subfield subtraction
  const C={};
  for(const b of bs){
   let b0=b,B=1;while(b0%p===0){b0/=p;B*=p}
   let v=Array(m+1).fill(0); for(let h=1;h<=B;h++)v[h]=1;
   for(const c of cycles) if(c[0]*b0%n===0) {
    let w=Array(m+1).fill(0);
    for(let r=0;r<=m;r++)for(let h=0;h<=B&&r+h*c.length<=m;h++) w[r+h*c.length]+=v[r];
    v=w;
   }
   for(const a of bs) if(a<b&&b%a===0) for(let r=0;r<=m;r++) v[r]-=C[a][r];
   C[b]=v;
  }
  let v=C[m].slice();
  for(const e of ds) if(e<d&&d%e===0) for(let r=0;r<=m;r++) v[r]-=N[e][r];
  N[d]=v;
 }
 // Direct enumeration on split roots, record periods and minimal subfield.
 let q=1; for(let i=0;i<k;i++)q=q*p%n;
 if(q===1||n===1) {
  const D=Object.fromEntries(ds.map(d=>[d,Array(m+1).fill(0)]));
  const h=Array(n).fill(0);
  function dfs(j,r){
   if(j===n) {
    for(const b of bs){
      let B=1,b0=b;while(b0%p===0){B*=p;b0/=p}
      if(h.every((x,i)=>x===0||(x<=B&&i*b0%n===0))){if(b!==m)return;break;}
    }
    for(const d of ds){let a=1;for(let i=0;i<d;i++)a=a*p%n;if(h.every((x,i)=>x===h[(i*a)%n])){D[d][r]++;break;}}
    return;
   }
   for(let x=j===0?1:0;x<=H;x++){h[j]=x;dfs(j+1,r+x)}
  }
  dfs(0,0);
  for(const d of ds)for(let r=0;r<=m;r++)check(N[d][r],D[d][r]);
 }
 return N;
}
for (const x of [[2,2,3],[2,4,5],[2,4,10],[2,4,15],[2,4,20],[2,6,14],[3,2,24],[2,2,5],[2,2,10],[2,1,5]]) console.log(x,census(...x));
```
