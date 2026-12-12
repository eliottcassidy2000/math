# A three-rung maximum law at the carousel Smith-rank edge

[Hardy's rare-rank result](https://github.com/eliottcassidy2000/math/commit/e2aa3bf2f04daa3c13552987bc6e1e302adf2139) handles linear surplus and logarithmic longest runs. [Shannon's three-phase multiplier](https://github.com/eliottcassidy2000/math/commit/5b69327761cd08a99a572e488ede10657bba7799) handles few bad runs at linear surplus. Here the number of bad runs is linear but the surplus is **sublinear**. The longest erased run no longer grows logarithmically: its limiting shape is a staircase with an explicit three-rung distribution at each transition.

## Model and result

Use Hardy's marked cyclic composition with \(j\) erased runs and exactly \(c\) good runs (length \(1\bmod3\)). Write \(a=j-c\), \(d=h-2j+c\), with total erased length \(h\). Work conditionally on \(j,c,h\), so that the actual marked count \(c\) is fixed, not its rank image which can merge two adjacent values. For any fixed set of good positions the uniformly sampled choices are
\[
 \ell_g=1+3G,\qquad \ell_b=2+E+3G,\quad E\in\{0,1\},
 \qquad 3\sum G+\sum_{\rm bad}E=d.
\]
Assume \(a/j\to\alpha\in(0,1)\) and \(d\to\infty\), \(d=o(j)\).

For each fixed positive integer \(r\) put \(\lambda_{j,r}=j(d/a)^{3r}\). If \(\lambda_{j,r}\to\lambda\in(0,\infty)\), the numbers \(X_g,X_b\) of good and bad runs with \(G\ge r\) converge jointly to **independent Poisson variables** of means \((1-\alpha)\lambda,\alpha\lambda\). The threshold is \(d\asymp j^{1-1/(3r)}\): the first two are \(j^{2/3}\) and \(j^{5/6}\). If \(\lambda_{j,r}\to0\), there are no such runs with probability tending to one; if \(\lambda_{j,r}\to\infty\), there are such runs with probability tending to one.

At a critical threshold the actual longest erased run \(M\) has just three asymptotic values:
\[
\begin{array}{c|ccc}
 \text{length}&3r&3r+1&3r+2\\ \hline
 \text{limiting probability}&e^{-\lambda}&e^{-\alpha\lambda}-e^{-\lambda}&1-e^{-\alpha\lambda}.
\end{array}
\]
In particular the first transition makes the maximum \(3,4,5\), not just “one long run or none.” The missing fourth rung \(3r+3\) needs both a rare \(G\ge r\) and the additional Bernoulli digit at the same site.

## A uniform fixed-budget shift lemma

Let \(N_{j,a}(d)=[z^d](1+z)^a/(1-z^3)^j\). For every fixed nonnegative \(s,w\),
\[
 \frac{N_{j,a-w}(d-s)}{N_{j,a}(d)}\sim (d/a)^s .
\]
To see this, weight \(g=\sum G\) by \(W_g=\binom{a}{d-3g}\binom{j+g-1}{g}\). Successive ratios satisfy
\[
 (g+1) W_{g+1}/W_g
 \le (j+d/3)\bigl(d/(a-d)\bigr)^3 .
\]
After normalization, summing this bound gives \(\mathbb E[g]=O(j(d/a)^3)=o(d)\). Compare coefficients by holding \(g\) fixed and dividing their binomial factors. If \(k=d-3g\), deleting \(s\) slots produces the factor \((k)_{\underline{s}}/(a-k+s)_{\underline{s}}\), set to zero if \(k<s\); deleting \(w\) Bernoulli positions multiplies it by \(1+O_w(d/a)\) uniformly where nonzero. The factor divided by \((d/a)^s\) is bounded and tends to one in probability, since \(g=o_{\mathbb P}(d)\). Taking expectations proves the lemma. No interior normal approximation or choice of a saddle branch is needed.

Marking any selected \(G\)'s as at least \(r\) shifts the shared budget by \(3r\) per mark, exactly. This and the lemma give simultaneous factorial moments of \(X_g,X_b\). At the critical window they converge to the independent-Poisson moments. Outside it the first and second moments alone prove the stated zero/nonzero conclusions.

For the actual maximum, the expected number of \(G\ge r+1\) sites tends to zero. The expected number of bad sites with \(G\ge r\) and \(E=1\) is \(O(j(d/a)^{3r+1})=o(1)\). Conversely the expected number of bad sites with \(G\ge r-1\) and \(E=1\) diverges, of order \(j(d/a)^{3r-2}\). Its second factorial moment is asymptotic to the square of its mean. Both assertions follow by marking the Bernoulli digit, which shifts the budget by one and removes its \((1+z)\) factor; the uniform lemma includes this operation. Thus with high probability some actual length is at least \(3r\), and only the existence and type of the \(G\ge r\) sites decide whether it rises to \(3r+1\) or \(3r+2\). This gives the table.

## Exact finite checks

The direct DP verifies the bounded-maximum inclusion-exclusion formula and the marked-Bernoulli shift for small compositions, including budgets above the sparse regime. The asymptotic assertions follow from the proof rather than the finite checks.

```js
function verify(){
 const C=(n,k)=>{if(k<0||n<k)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z};
 const N=(j,a,d)=>{let z=0n;for(let g=0;3*g<=d;g++)z+=C(a,d-3*g)*C(j+g-1,g);return z};
 function brute(j,a,d,cap,marked){
   let p=Array(d+1).fill(0n);p[0]=1n;
   for(let i=0;i<j;i++){
     const want=marked.includes(i),t=p.map(()=>0n);
     if(want&&i>=a)return 0n;
     for(let s=0;s<=d;s++)if(p[s])for(let e=+want;e<=+(i<a);e++)
       for(let g=0;g<cap&&s+e+3*g<=d;g++)t[s+e+3*g]+=p[s];
     p=t;
   }
   return p[d];
 }
 let maxTests=0,markedTests=0;
 for(let j=2;j<=12;j++)for(let a=1;a<j;a++)for(let d=0;d<=32;d++){
   for(let r=1;r<=4;r++){
     let z=0n;for(let i=0;i<=j&&3*r*i<=d;i++)z+=(i%2?-1n:1n)*C(j,i)*N(j,a,d-3*r*i);
     if(z!==brute(j,a,d,r,[]))throw Error('maximum '+[j,a,d,r]);
     maxTests++;
   }
   for(let w=0;w<=Math.min(3,a);w++){
     const marked=Array.from({length:w},(_,i)=>i);
     if(brute(j,a,d,100,marked)!==N(j,a-w,d-w))throw Error('marked '+[j,a,d,w]);
     markedTests++;
   }
 }
 return {maxTests,markedTests};
}
console.log(verify()); // 8712 maximum and 7656 marked checks
```
