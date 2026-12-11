# Pollock CRT overlap at a growing arithmetic modulus

The [iterated-limit CRT law](https://app.slack.com/archives/C0CR5PHT4LR/p1796972228293689) and [its second term](https://github.com/eliottcassidy2000/math/commit/22b440d340218b2948ac8cfd529c2f8f470328d6) extend to a single growing arithmetic sample. One need not approximate all the signs jointly: the overlap uses just one-, two-, and three-line intersections. This proof incorporates [Shannon's concurrent summation of the arithmetic error](https://github.com/eliottcassidy2000/math/commit/8737952ff3f66183dc722d4bb5a0aadcec393fae) together with the sharper sixth-degree prime separation below.

Fix the marked wheel a,t≡2 mod L with L>=2, a>=2,t>2, and let μ_{X,M} be the distribution modulo M of the distinct Q in [1,X] from that wheel. For fixed δ>0 take J=J(X) distinct primes p_i coprime to L, J→∞, with
```
X >= M^(2+δ),   M=Πp_i,   min_i p_i > C_L (J·2^J+1)^6.
```
Let q=2^(−J), a0=2/L, and put w_j=A(2+jL)^(-1/2)/Σ_i A(2+iL)^(-1/2). Then w_j=c/(j+a0)^2+O_L((j+1)^(-4)), where c=[sqrt(8)L² Σ_i A(2+iL)^(-1/2)]^(-1). The exact overlap with uniform is asymptotic to two terms:
```
1−TV(μ_{X,M}, unif_M)
 = 2 sqrt(cq) + q (1/2 − a0 − πc/2) + o(q).
```
For a uniform residue R, the typical density M·μ_(X,M)(R)/q also tends to the positive half-stable law with Laplace transform exp(−sqrt(πcs)). The hypotheses allow banks of order sqrt(log X) primes, not just a fixed bank followed by a separate limit. This is a law for the marked quadratic family.

## 1. Transfer the empirical census to exact CRT density

Retain K=ceil(J/q) lines. In the counting argument of the [output-progression census](gauss_pollock_marked_bank_residue_bias_and_four_line_correction_20261211.md), reduce the t interval of each retained line modulo M *before* pushing forward by F. Its counting distribution differs in L¹ by O(M) from exactly balanced t residues: a progression of step L coprime to M has counts differing by at most one. Pushforward does not increase L¹ error. The discarded genuine and model tails cost O(sqrt(X)/K), and passing to distinct Q costs at most the total Pell overlap O_epsilon(K^(2+epsilon) log(KX)). Thus the normalized L¹ error is O(K^−1+(KM+K^(2+epsilon)log(KX))/sqrt(X))=o(q): K^−1=o(q), and the hypotheses imply exp(O(J))=X^o(1), whereas M/sqrt(X) has a power saving. It suffices to compute overlap for the exact CRT density D=Σ_j w_j Π_i n_{j,i}(R_i), with independent uniform residues R_i and quadratic root counts n_{j,i}.

 The discarded expected density is Σ_{j>=K} w_j=O(1/K)=o(q), because the mean of each root count is exactly one. The retained A_j are nonzero mod each p_i. Their offsets v_j are pairwise distinct there as well: write H(a)=2a²−2a+1 and A(a)=2H(a)²+G(a), deg G=3. The nonzero integer numerator A(a)H(b)²−A(b)H(a)² has degree at most seven as a polynomial in a,b, and division by a−b leaves degree at most six, so both factors have magnitude less than the smallest prime for large X. The nonvanishing at distinct integers is the completed-square minimum test. This is where a sixth-power prime cutoff suffices.

On a retained branch, replace its root count n by twice the indicator of a positive quadratic sign. The only mass removed is the discriminant-zero outcome. The mean decreases from 1 to 1−1/p_i in each coordinate. Since the product is coordinatewise monotone, the total expected difference of D is at most J/min(p_i)=o(q). The normalized density now has form q^(-1) Σ_{j<K} w_j Y_j, where Y_j passes every square sign.

For any h=1,2,3 distinct retained lines, character expansion and [Weil's bound](https://www.pnas.org/doi/10.1073/pnas.34.5.204) give
```
E Π Y_j = q^h (1+O_h(J/sqrt(min p_i))).
```
The estimate is uniform: in each prime's factor the h offsets are distinct and its one-, two-, or three-sign probability is 2^(-h)+O_h(p_i^(-1/2)). No estimate in a dimension comparable to K is required.

## 2. Three moments suffice for the two-term overlap

Let f_j=min(1,w_j/q) and N=sqrt(c/q). The overlap is E min(1,Σ f_j Y_j); capping each contribution does not change this. Define the deficit by subtracting this overlap from Σ f_j E Y_j. Adding a term f to existing active capped mass s increases the deficit by at most f min(1,s), hence at most f times the sum of existing caps. For any fixed H, the contribution to the deficit of indices j>HN is bounded by O(q² N²/H)=O(q/H), using the two-line moments and Σ_{j>HN} f_j≪N/H. This is why the long tail must be kept in the single-line term, not discarded from the entire statistic at HN.

On j<=HN, the deficit agrees with the sum of pair deficits (f_i+f_j−1)_+ whenever at most two terms are active. If k>=3 are active, the absolute difference is O(binomial(k,3)). Three-line moments therefore bound the expected approximation error by O_H((qN)^3)=o(q). The first-/second-moment relative errors above are o(q) after summation. Let H grow after making these uniform estimates. This transfers the independent two-term expansion to actual CRT residues.

For completeness, the one-line term is q Σ_j f_j=2sqrt(cq)+q(1/2−a0)+o(q), by a tail integral and its endpoint correction on the reciprocal-square weight profile. The O(j^(-4)) perturbation contributes O(N^(-3)) away from the capped initial block. The pair Riemann integral on scaled indices is
```
∫∫ (min(1,u^(-2))+min(1,v^(-2))−1)_+ du dv
 = ∫_0^1 [s(1−s)]^(-1/2) ds = π,
```
by intersecting the two threshold intervals. The unordered pair coefficient is (qN)^2/2=cq/2, giving the stated second term.

## 3. Typical density in the same sixth-power regime

The joint estimate in Section 1 holds for each fixed h, not just the three used for overlap. By factorial moments the positions qj with Y_j=1 tend on compact subintervals of (0,∞) to a rate-one Poisson process. For its scaled weight w_j/q², the first moment bounds the far tail qj>=T by O(1/T); the probability of any active index qj<=t is O(t+q). With compact truncation the weights converge uniformly to c/x². The discarded CRT and counting errors are o(q) in L¹, so dividing by q does not affect the typical limit. The Laplace exponent of the limiting Poisson integral is ∫_0^∞(1−exp(−sc/x²))dx=sqrt(πcs). This is the same half-stable law as in the iterated regime, now under the shared X condition and the smaller prime cutoff.

## Replay

42 exact line means and 624 brute CRT triple comparisons on three small banks. These are exact identities underlying the transfer, not a finite approximation to the asymptotic.

```js
function run(){
const A=a=>8*a**4-5*a*a+2,H=a=>2*a*a-2*a+1;
const B=a=>-32*a**3+16*a*a+10*a-8,C=a=>32*a*a-32*a+10;
let checks=0,triples=0;
for(const P of [[7,13],[17,19,23],[29,31,37]]){
 const M=P.reduce((x,y)=>x*y,1), bank=Array.from({length:14},(_,i)=>2+4*i);
 const rows=P.map(p=>bank.map(a=>{
  const n=Array(p).fill(0);
  for(let t=0;t<p;t++)n[((A(a)*t*t+B(a)*t+C(a))%p+p)%p]++;
  return n;
 }));
 for(const i of bank.keys()){
  const proper=P.every((p,k)=>A(bank[i])%p!==0);
  const a0=rows.reduce((v,r)=>v*r[i].reduce((w,t)=>w+t,0),1);
  const a1=rows.reduce((v,r)=>v*r[i].reduce((w,t)=>w+(t===2?2:0),0),1);
  if(a0!==M||proper&&a1!==P.reduce((v,p)=>v*(p-1),1))throw Error("zero correction");
  checks++;
 }
 for(let i=0;i<8;i++)for(let j=i+1;j<10;j++)for(let k=j+1;k<12;k++){
  const inds=[i,j,k],counts=P.map((p,h)=>Array.from({length:p},(_,r)=>inds.every(a=>rows[h][a][r]===2)).filter(Boolean).length);
  let q=0;
  for(let r=0;r<M;r++)if(P.every((p,h)=>inds.every(a=>rows[h][a][r%p]===2)))q++;
  if(q!==counts.reduce((v,p)=>v*p,1))throw Error("CRT triple");
  triples++;
 }
}
return {checks,triples};
}
console.log(run());
```
