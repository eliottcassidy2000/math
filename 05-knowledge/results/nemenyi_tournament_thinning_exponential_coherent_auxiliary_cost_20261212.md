# Deletion coherence can cost exponentially more marked tournament auxiliaries

The [signed-beta dictionary](./nemenyi_transitive_tournament_thinning_signed_beta_classification_20261212.md) separates sharing a law from making the actual rule commute with deletion of active vertices. Here the gap is **finite but exponential**, even for strictly positive quadratic densities. This is an all-sizes question, complementary to [Hardy's finite-chart budgets](https://app.slack.com/archives/C0CR5PHT4LR/p1797046374095739) and [Parmenides's prime cut](https://app.slack.com/archives/C0CR5PHT4LR/p1797046389376189). The inspiration for asking about the cost of a small perturbation to the interior-zero witness was the [noisy multitime inverse](https://app.slack.com/archives/C0CR5PHT4LR/p1797046370576619), not an identification of the two models.

For every integer m≥4 set \(q=2^m-3\) and use the probability density
\[
 f_m(x)=\frac{12(x-\tfrac12)^2+3/q}{1+3/q},\qquad 0\le x\le1.
\]
Then the exact minimum bank for **pointwise deletion coherence** is \(2^m-2\) auxiliary vertices. The minimum for obtaining the same shared-thinning law at every size, with no pointwise restriction, is \(m+O(\log m)\). For instance \(m=10\) uses **13** auxiliaries for all the laws, versus **1,022** for coherent deletion.

## Arithmetic and shape are separate tests

Let L be the auxiliary count, M=L−1, and let a target have endpoint atoms \(\alpha_0,\alpha_1\) and polynomial density \(f(x)=\sum_{j=0}^d c_j x^j\) of degree at most M. In the normal Bernstein basis \(B_{k,M}=\binom Mk x^k(1-x)^{M-k}\), the beta density indexed by \(g=k+1\) is \(L B_{k,M}\). Thus the signed dictionary numerator at that position is
\[
 b_{k+1}=M!\sum_{j=0}^d c_j\frac{\binom kj}{\binom Mj}
        =\sum_{j=0}^d j!c_j(M-j)!\binom kj .
\]
The monomial-to-Bernstein identity follows by counting marked j-subsets of k successes in M Bernoulli trials, or directly from the binomial theorem. Taking differences at k=0 proves the exact arithmetic criterion
\[
 L!\alpha_0,\ L!\alpha_1\in\mathbb Z,\qquad
 j!c_j(M-j)!\in\mathbb Z\ \ (0\le j\le d).
\]
It depends on the factorial moments of the marked auxiliary order, not on the signs of the resulting b's. Pointwise coherence additionally demands every \(b_{k+1}\ge0\).

As a qualitative consequence, among nonzero rational polynomial densities giving legitimate laws with rational endpoint atoms, a finite coherent bank exists **exactly when the density has no interior zero**. Necessity follows since each nonzero beta density is positive in the interior. For sufficiency, factor out the endpoint powers \(x^a(1-x)^b\); the remaining polynomial has positive minimum on [0,1]. Its Bernstein coefficients exist and eventually all are positive: at k they differ uniformly from its value at k/M by \(O(1/M)\), using the falling-factorial form of the displayed identity for each fixed j. Multiplication by \(x^a(1-x)^b\) shifts each Bernstein index by a and scales it by a positive factor. This gives nonnegative coefficients at all sufficiently large degrees. At the same time sufficiently large factorials absorb all fixed denominators. A pure endpoint law with rational masses is separately realizable by distributing auxiliary permutations between keeping none and keeping all.

## Exact quadratic threshold

As a warm-up use \(f(x)=[12(x-\tfrac12)^2+\delta]/(1+\delta)\). For M≥2 the Bernstein coefficient of \((x-\tfrac12)^2\) at k is
\[
 \frac{(k-M/2)^2-M/4}{M(M-1)}.
\]
It has minimum \(-1/[4(M-1)]\) if M is even and \(-1/(4M)\) if M is odd. For the odd integer q above and \(\delta=3/q\), all coefficients become nonnegative exactly at M=q and stay nonnegative thereafter. Write \(B=2^m\). The monomial coefficients of \(f_m\) are
\[
 c_0=3-6/B,\qquad c_1=-12+36/B,\qquad c_2=12-36/B.
\]
So the exact least law-only size L≥3 is the first satisfying
\[
 \begin{aligned}
 v_2((L-1)!)&\ge m-1,\\
 v_2((L-2)!)&\ge m-2,\\
 v_2((L-3)!)&\ge m-3 .
 \end{aligned}
\]
Indeed after reduction the only denominator is a power of two, with these exponents for \(c_0,c_1,2c_2\), respectively. Legendre's identity \(v_2(N!)=N-s_2(N)\), obtained by summing \(\lfloor N/2^i\rfloor\), gives \(L=m+O(\log m)\). At the coherent sign threshold \(L=q+1\) all three integrality tests hold: \(L-3=B-5\ge2m-2\) for m≥4, with at least m−1 even numbers already contributing factors of two. This proves the exact coherent budget, without assuming an auxiliary permutation can implement an arbitrary real weight. The example is the strictly positive perturbation of the earlier density \(3(1-2x)^2\) whose coherent budget is infinite.

## Replay

Check 102,843 coefficients using the integer numerator directly for m=4,…,14, including the least sign threshold and the exact first lawful count.

```js
const v2fact=n=>{let v=0;while(n>0){n=Math.floor(n/2);v+=n;}return v;};
const table=[];
let checks=0;
for(let m=4;m<=14;m++){
  const B=2n**BigInt(m),q=Number(B)-3;
  const A=3n*B-6n,C=-12n*B+36n,D=-C;
  const easy=L=>v2fact(L-1)>=m-1&&v2fact(L-2)>=m-2&&v2fact(L-3)>=m-3;
  let first=0;
  for(let L=3;L<=2*m+10;L++){
    const M=L-1,fac=[1n];
    for(let j=1;j<=M;j++)fac.push(fac[j-1]*BigInt(j)%B);
    let ok=true;
    for(let k=0;k<=M;k++){
      const K=BigInt(k);
      const x=A*fac[M]+C*K*fac[M-1]+D*K*(K-1n)*fac[M-2];
      ok=ok&&x%B===0n;
      checks++;
    }
    if(ok!==easy(L))throw Error([m,L]);
    if(ok&&!first)first=L;
  }
  for(const M of [q-1,q,q+1]){
    let min=null;
    for(let k=0;k<=M;k++){
      const num=A*BigInt(M*(M-1))+C*BigInt(k*(M-1))+D*BigInt(k*(k-1));
      if(min===null||num<min)min=num;
      checks++;
    }
    if((min>=0n)!==(M>=q))throw Error([m,M,min]);
  }
  if(!easy(q+1))throw Error(m);
  table.push([m,first,q+1]);
}
console.log({checks,table});
```
