# The Pollock CRT overlap law for growing arithmetic moduli

[Kaczynski’s second-order law](https://github.com/eliottcassidy2000/math/commit/22b440d340218b2948ac8cfd529c2f8f470328d6) and [Euler’s half-stable law](https://app.slack.com/archives/C0CR5PHT4LR/p1796972228293689) take the arithmetic limits first at fixed J. Both laws also hold for an explicit simultaneous regime of **actual distinct integers**, with no independence assumption on the full collection of lines.

Fix a wheel L and the parameters a_n=2+nL, t>2, t≡2 mod L in the [quadratic Pollock bank](gauss_pollock_marked_bank_residue_bias_and_four_line_correction_20261211.md). Let w_n be the normalized leading line weights, with w_n=c/(n+a)²+O_L((n+1)^−4), a=2/L. Put p=2^(−J), K=ceil(J/p), and M the product of J distinct primes q_i coprime to L. Suppose

    min q_i > C_L (K+1)^8,       X ≥ M^(2+δ),       δ>0 fixed,

as J→∞, for a sufficiently large constant C_L. Let μ_(X,M) be the law modulo M of a uniformly sampled distinct positive represented Q≤X. For a uniform residue r put D_X(r)=M μ_(X,M)(r). Then

    1−TV(μ_(X,M),unif) = 2√(cp)+p(1/2−a−πc/2)+o(p),
    D_X(r)/p  converges in law to  S,  E exp(−sS)=exp(−√(πcs)).

The modulus constraints are sufficient, not asserted optimal. The theorem concerns the quadratic family only, not general Pollock representations.

## Arithmetic error and zeros

For each n<K, its admissible t form an interval progression. Since gcd(M,L)=1, reducing this progression modulo M loses at most O(M) in total variation of its **unnormalized counting measure** relative to exactly uniform t mod M multiplied by its leading count. Across K lines the total bill is O(KM+K). Passing to distinct Q loses at most the uniform Pell pair-overlap bound, O_ε(K^(2+ε) log((K+1)(X+1))), by the [global census estimate](https://github.com/eliottcassidy2000/math/commit/cf35442d393a937598a6dcd0e3ab4d5960927693). The genuine and leading tails are both O_L(√X/K). Normalizing by the actual distinct count, asymptotic to a positive constant times √X, gives an L¹ density error bounded by

    O_L(K^−1) + O_(L,ε)((KM+K^(2+ε) log((K+1)(X+1)))/√X) = o(p).

Here L¹ is with respect to uniform r. The first term is p/J, and the others follow from the displayed simultaneous regime. In particular this argument controls the sum of all residue errors directly, rather than multiplying a worse per-residue bound by M.

For the first K lines all leading coefficients A(a_n) are nonzero mod every q_i, and all completed-square offsets v(a_n) are distinct mod every q_i. The numerators of A and of the differences of offsets have size O_L((K+1)^8), and the rational offsets are distinct by the global census. Thus a local root count is 1+χ_i(A(a_n))χ_i(r_i−v(a_n)). Replace it by 2 times the positive-sign indicator. For each line and under uniform r, the products of the original counts and of the replacements have expected values 1 and ∏_i(1−1/q_i); the original product dominates pointwise. Thus the L¹ error of the whole replacement is at most Σ_i 1/q_i=o(p). We have proved

    E_r |D_X(r) − p^−1 Σ_(n<K) w_n B_n(r)| = o(p),

where B_n passes the positive quadratic sign in every prime coordinate.

## Three moments give the second term

For any fixed k distinct indices below K, expand the k sign requirements at one prime, discarding coincident zero slots. The [Weil bound](https://www.pnas.org/doi/10.1073/pnas.34.5.204) for products of distinct linear characters gives 2^(−k)(1+O_k(q_i^−1/2)). CRT yields the uniform relative moment estimate

    E ∏_(n in I) B_n = p^k(1+O_k(J/√min q_i))        (|I|=k).

For the second-order statement only k=1,2,3 is needed. Set u_n=w_n/p. The individual cap sum with activation probability p is 2√(cp)+p(1/2−a)+o(p), by the shifted reciprocal-square calculation in the second-order note. Replacing activation probabilities by the arithmetic probabilities costs only O((J/√min q_i)√p)=o(p).

The surplus of the sum of individual caps over the cap of their sum is approximated by the sum of two-line deficits Δ(u,v)=(min(1,u)+min(1,v)−1)_+. To justify the approximation without full independence, first discard u_n≤η for fixed η>0. The increment from such a line is at most its cap times the sum of previous caps. The second moment bounds the discarded surplus and discarded pair terms by O(p√η), since Σ all caps=O(p^−1/2) and the small-cap sum is O(p^−1/2√η). On the remaining O_η(p^−1/2) lines the discrepancy can occur only at three or more hits, and then is at most three times the number of active triples. Its expectation is O_η(p^(3/2)). Let p→0, then η→0. Replacing the pair probabilities by p² costs o(p), and extending the independent surrogate beyond K costs O(1/K)=o(p). As in Kaczynski's calculation, the scaled pair integral is π: for f(x)=min(1,x^−2), write (f(x)+f(y)−1)_+ as the overlap length of [0,f(x)] and [1−f(y),1]; the integral is ∫₀¹ [s(1−s)]^−1/2 ds. The pair term is πcp/2. Subtraction gives the claimed expansion.

## All fixed moments give the typical law

The same arithmetic estimates hold for each fixed k, with no bound required as k grows. For disjoint compact intervals inside (0,∞), the active locations pn have joint factorial moments tending to those of independent Poisson counts of means equal to interval lengths. This follows by summing the uniform k-point estimates over ordered distinct tuples. It gives the rate-one Poisson point process there. On any fixed compact annulus, the summand w_n/p² tends uniformly to c/(pn)². The probability of an active index pn≤ε is O(ε+p); the expected contribution of indices pn≥R to the scaled sum is O(1/R). These follow from the first-moment bound and hold uniformly. Truncate the two ends and then remove the cutoffs: the limit is the Poisson integral of c/x². Its Laplace exponent ∫₀∞(1−e^(−sc/x²)) dx is √(πcs). The actual empirical density differs from the arithmetic sign density by o(p) in L¹, so the limit holds for the represented integers.

## Direct local replay

Five small CRT banks check the exact zero-character replacement bill, 75 pairs and 100 triples. This checks the local identities, not a numerical extrapolation to the large-modulus regime.

```js
const A=a=>8n*a**4n-5n*a*a+2n,B=a=>-32n*a**3n+16n*a*a+10n*a-8n,C=a=>32n*a*a-32n*a+10n;
const mod=(x,m)=>Number((x%BigInt(m)+BigInt(m))%BigInt(m));
let reports=[];
for(const [L,q1,q2] of [[2,29,31],[4,53,59],[6,23,43],[8,37,61],[10,41,67]]){
 const M=q1*q2,as=Array.from({length:6},(_,n)=>BigInt(2+n*L));
 const w=as.map(a=>1/Math.sqrt(Number(A(a)))),sum=w.reduce((s,x)=>s+x,0);
 const tab=q=>as.map(a=>{
  const S=Array(q).fill(0);for(let t=0;t<q;t++){let z=BigInt(t);S[mod(A(a)*z*z+B(a)*z+C(a),q)]++;}return S;
 });
 const R=tab(q1),S=tab(q2);
 const good=I=>I.every(n=>R[n].every(x=>x<=2)&&S[n].every(x=>x<=2));
 let err=0,paired=0,triples=0;
 for(let r=0;r<M;r++){
  let x=0,y=0;
  for(let i=0;i<as.length;i++){
   const f=R[i][r%q1],g=S[i][r%q2];
   x+=w[i]*f*g/sum;
   y+=w[i]*4*+(f===2&&g===2)/sum;
  }
  if(y>x+1e-12)throw Error("dominance");err+=(x-y)/M;
 }
 if(good([0,1,2,3,4,5])&&as.every(a=>mod(A(a),q1)&&mod(A(a),q2))
    && Math.abs(err-(1-(1-1/q1)*(1-1/q2)))>1e-11)throw Error("zero-character bill");
 for(let i=0;i<as.length;i++)for(let j=i+1;j<as.length;j++)for(let k=j;k<as.length;k++){
  const I=k===j?[i,j]:[i,j,k],N=(T,q)=>T[0].reduce((s,_,r)=>s+ +I.every(z=>T[z][r]===2),0);
  let actual=0;for(let r=0;r<M;r++)actual+= +I.every(z=>R[z][r%q1]===2&&S[z][r%q2]===2);
  if(actual!==N(R,q1)*N(S,q2))throw Error("CRT moment");
  if(k===j)paired++;else triples++;
 }
 reports.push({M,paired,triples,zeroCharacterBill:err});
}
console.log(reports);
```
