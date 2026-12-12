# Exact phase-versus-axis tradeoff in a finite-field line frame

[Euler's quintic line read](https://app.slack.com/archives/C0CR5PHT4LR/p1797060443281449) shows that a one-axis line chart can need a large phase alphabet even when the center has order five. If multiple axes per line are allowed, one can trade phase precision for internal permutation cycles. The exact cost holds for any equivariant line-slotted monomial frame, whether or not its construction factors through scalar normalization. The [prime-slot cost argument](https://github.com/eliottcassidy2000/math/commit/7c25f35137a7b4e776e0ba109953b880c6798564) suggests using the order of a single lift as a lower-bound certificate.

Let \(G=\mathrm{SL}_n(\mathbf F_q)\), \(n\ge2\), and let the allowed monomial phases be the \(M\)-th roots of unity. A line-slotted frame has a nonempty finite set of axes over each projective line, and its underlying axis permutation projects to the usual action on lines. Require faithfulness **on the scalar center**, of order \(g=\gcd(n,q-1)\). For each prime \(\ell\mid g\) write
\[
 a_\ell=v_\ell(q-1),\quad b_\ell=v_\ell(M),\qquad
 R_\ell=\ell^{\max(0,a_\ell-b_\ell)}.
\]
Then the exact minimum number of axes **per line** is
\[
 \max\!\left(1,\sum_{\ell\mid g,\ R_\ell>1} R_\ell\right).
\]
One may additionally demand that the center fix each individual axis and act only by phase. This is possible exactly when \(v_\ell(M)\ge v_\ell(g)\) for every \(\ell\mid g\), and in that case it costs no extra axes.

In the quintic example \(q=101\), the per-line axis counts at phase orders \(1,5,25\) are respectively \(25,5,1\). With five phases, a hidden five-cycle within each line absorbs the extra lift, while the central generator itself acts diagonally by fifth roots. Different primes need not multiply their axis costs: for \(n=15,q=181,M=3\), the exact budget is \(3+5=8\) axes per line.

**Lower bound independent of scalar normalization.** Fix any line and choose a basis with that line first. For a generator \(u\) of \(\mathbf F_q^\times\), the line stabilizer contains \(D=\operatorname{diag}(u,\ldots,u,u^{-(n-1)})\), of order \(q-1\). Its powers contain the whole scalar center. The central action is faithful on every fiber: an element acting identically on one fiber would act identically on all by centrality and transitivity on lines. Hence the image of \(D\) on the selected fiber must retain the full \(\ell^{a_\ell}\)-part of its order for each \(\ell\mid g\); losing even one \(\ell\)-adic digit makes its central order-\(\ell\) power invisible. A monomial permutation cycle of length \(L\), with product of its edge phases \(\omega\), has order \(L\,\operatorname{ord}(\omega)\). For each uncovered prime \(\ell\) there must therefore be a cycle whose length is divisible by \(R_\ell\). Assign each uncovered prime to a witnessing cycle. If a cycle serves several distinct primes, its length is at least the product of their \(R_\ell\), which is at least their sum. Summing gives the lower bound. If the center must act diagonally, its order also has to divide the phase alphabet order, since every matrix is then diagonal with entries in that alphabet.

**Attainment.** Realize a generator of \(\mathbf F_q^\times\) by one disjoint cycle of length \(R_\ell\) for each \(R_\ell>1\), using one wrap phase of order \(\ell^{b_\ell}\) to obtain order \(\ell^{a_\ell}\) on that block. Covered primes can be supplied as extra coprime wrap phases on any one existing cycle, or one single slot if there is no uncovered prime. This element has order dividing \(q-1\) and retains all central primary orders. Choose one vector on each line, read each transporter as its target line and scalar multiplier, and apply the constructed cyclic monomial action of the multiplier to the axes over that line. The scalar multiplication rule makes this a genuine group action. If \(b_\ell\ge v_\ell(g)\), the central primary powers kill the \(\ell\)-part of the cycle lengths, and so act by phase only. The construction can be taken over \(\mathbf Z[\zeta_M]\); the lower bound is specifically for this monomial architecture, not for arbitrary integral matrices.

The replay independently solves the finite cycle-length covering problem for 6,496 parameter choices and compares its minimum with the formula.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function val(n,p){let v=0;while(n%p===0){n/=p;v++;}return v;}
function trial(Q,n,M){
 const N=Q-1,c=gcd(n,N),p=[];for(let j=2,r=c;j<=r;j++)if(r%j===0){p.push(j);while(r%j===0)r/=j;}
 const need=p.map(j=>j**Math.max(0,val(N,j)-val(M,j)));
 const R=1<<p.length,d=Array(R).fill(Infinity);d[0]=0;
 for(let a=0;a<R;a++)for(let L=1;L<=N;L++)if(N%L===0){
  let h=0;for(let j=0;j<p.length;j++)if(L%need[j]===0)h|=1<<j;
  d[a|h]=Math.min(d[a|h],d[a]+L);
 }
 const expected=Math.max(1,need.filter(x=>x>1).reduce((s,x)=>s+x,0));
 if((p.length?d[R-1]:1)!==expected)throw Error({Q,n,M,d,expected});
 return expected;
}
let k=0;for(const Q of [7,11,19,25,31,49,61,81,101,121,125,151,181,241,251,257])
 for(let n=2;n<=30;n++)for(const M of [1,2,3,4,5,6,8,9,10,15,25,30,60,125]){trial(Q,n,M);k++;}
console.log({checks:k,q101:[1,5,25].map(x=>trial(101,5,x)),q181:trial(181,15,3)});
```
