# Exact information in deep Haar refinements: an editable-tail correction
December 10, 2026. Combine the [constructive Haar digit decoder](exact_haar_power_cover_constructive_digit_decoder_20261210.md) with the [marked valuation entropy](https://app.slack.com/archives/C0CR5PHT4LR/p1796889110129139). The small cube and ninth-power tables are unchanged. At deeper mixed refinements a missing native position need not lose a whole digit: an earlier term can already have an editable tail.

Take any odd-prime Haar cover by disjoint progressions \(d_i+e_i\mathbb Z_{\ge0}\), with \(0\le d_i<e_i,\ \gcd(e_i,p-1)=1\), and remove any subset of its leaves. Denote the remaining set by \(S\), put \(\alpha_i=v_p(e_i)\), \(L=\operatorname{lcm}(e_i:i\in S)\), \(M=\sum_{i\in S}L/e_i\), \(q=p^{-M}\). A position is *native* if it belongs to one of the remaining progressions. For a native position \(k\) of leaf \(i\), define
\[
 b(k)=\sum_{j\in S}\max(0,\lceil(k-d_j)/e_j\rceil),\qquad
 P_k=(1-1/p)p^{-b(k)}.
\]
Its exact shell mass is \(P_k\), since the term of minimum valuation is unique.

For each missing native position \(n\) with \(k<n\le k+\alpha_i\), let \(A_k(n)\) count the remaining native positions \(m\in(k,n-\alpha_j-1]\) of leaves \(j\ne i\), counted with the corresponding \(\alpha_j\). Put
\[
 \Delta(k)=
 \sum_{\substack{k<n\le k+\alpha_i\\ n\text{ not native}}}p^{-A_k(n)}.
\]
Then mutual information in base-\(p\) units between the Haar output and all revealed inputs is exactly
\[
 \boxed{\frac{\sum_{0\le k<L,\ k\ {\rm native}}P_k[k-b(k)+\Delta(k)]}{1-q}
             +\frac{q}{1-q}(L-M).}
\]

## Why the penalty is a probability, not just a missing digit count

Condition on the minimum valuation \(k\). Its leading output digit is uniform on units, because the first leaf's residue power map permutes the units. Until the first editable tail, every present native position gives a fresh uniform leading digit of an unopened leaf; every missing position is fixed by the already-read leading digits and the addition carry. Indeed a leaf's next native position after starting is already beyond its own locked window, since \(e_j\ge\alpha_j+1\). The output prefix up to the first editable position therefore determines all leading choices so far. Once any tail is editable, the output stays uniform at every following digit, because that term has independent free digits at all future positions.

The first leaf itself becomes editable at \(k+\alpha_i+1\). At a missing position \(n\) before then, no earlier term has become editable exactly when all its candidate activations at \(m\le n-\alpha_j-1\) were zero. These native draws are independent fair digits up until their first nonzero, so the probability is \(p^{-A_k(n)}\). That is exactly the expected one-digit entropy penalty. The shell's baseline density ratio to Haar is \(p^{k-b(k)}\), because a Haar output would have mass \((1-1/p)p^{-k}\). Summing the shell entropy and using \(P_{k+L}=qP_k,\ b(k+L)=b(k)+M,\ \Delta(k+L)=\Delta(k)\) gives the box. Finally revealing independent inputs only translates the residual law, so its divergence from Haar is the requested mutual information.

## A deep refinement where the correction is visible

At \(p=3\), repeatedly refine the branch starting at 2. The full cover has leaves
\[
 (d,e)=(0,3),(1,3),(2,81),(5,9),(8,9),(11,27),(20,27),(29,81),(56,81).
\]
Reveal the ninth-power leaf at shift 5. In shell \(k=2\) the first leaf has order 81, with four locked digits. The missing position 5 costs only \(1/3\) of a trit conditional on that shell: the cube at position 3 activates with probability \(2/3\), and its tail is editable by 5. Equivalently the conditional normalized residue distribution is the law of \(U+3X^3+9Z^3\bmod243\), with \(U=\pm1\) equally likely. It has 108 classes of weight \(1/162\) and 18 of weight \(1/54\), and thus entropy \(\log_3 2+11/3\) rather than \(\log_3 2+3\).

For the whole observation, the boxed formula gives exactly \(243/6560\) trits. Replacing every early-tail probability by 1 would overstate it by \(81/1640\) trits. Exact replay, using rational integer arithmetic:
~~~js
const S=[[0,3],[1,3],[2,81],[8,9],[11,27],[20,27],[29,81],[56,81]];
const pow=n=>3n**BigInt(n), gcd=(a,b)=>b?gcd(b,a%b):a;
const add=([a,b],[c,d])=>{const x=a*d+c*b,y=b*d,g=gcd(x,y);return [x/g,y/g];};
const native=(n,[d,e])=>n>=d&&(n-d)%e===0;
const alpha=e=>{let v=0;while(e%3===0){e/=3;v++;}return v;};
let sum=[0n,1n];
for(let k=0;k<81;k++){
  const i=S.findIndex(t=>native(k,t));
  if(i<0)continue;
  const b=S.reduce((z,[d,e])=>z+Math.max(0,Math.ceil((k-d)/e)),0);
  let term=[BigInt(k-b),1n];
  for(let n=k+1;n<=k+alpha(S[i][1]);n++)if(!S.some(t=>native(n,t))){
    let count=0;
    for(let j=0;j<S.length;j++)if(j!==i)
      for(let m=k+1;m<=n-alpha(S[j][1])-1;m++)if(native(m,S[j]))count++;
    term=add(term,[1n,pow(count)]);
  }
  sum=add(sum,[2n*term[0],pow(b+1)*term[1]]);
}
sum=add([sum[0]*pow(72),sum[1]*(pow(72)-1n)],[9n,pow(72)-1n]);
if(sum.join()!=="243,6560")throw Error(sum);
~~~
This retains only the exact timing of the first editable input; tracking the later locked digits of other charts is unnecessary once that tail starts.
