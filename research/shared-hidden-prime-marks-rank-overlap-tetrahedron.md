# Shared hidden prime marks obey the rank of their overlap

**Proved, Dec. 11.** An unconditional product bound for a finite bank of fixed rational bases. It reads the rank of the bases hit *by the same prime*, not the number of quoted clocks. This extends [Euler’s entropy cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1797021081254419) to a family of rank-indexed overlap tests. It does not close the single-base medium corridor or give a multibase tilted transfer on actual primes.

## The rank-indexed cutoff

Let \(b_1,\ldots,b_m\) be fixed positive rationals. At good primes \(p\in[X,2X]\), put \(I_i(p)=(p-1)/\operatorname{ord}_p b_i\). For a nonempty set \(S\) of rows of positive rational multiplicative rank \(r=r(S)\), put
\[
D_S=\prod_{q\le H:\ \forall i\in S,\ q\mid I_i(p)}q,\qquad
U_S=\prod_{q>H:\ \forall i\in S,\ q\mid I_i(p)}q.
\]
The products run over primes \(q\). They can also use selected subsets of the displayed marks. Sample the good primes in \([X,2X]\), optionally in a fixed reduced residue class. For any event \(E\) of positive probability and any \(B,Y>0\),
\[
\Pr(U_S>Y\mid E)\le \Pr(D_S<B\mid E)+
  \frac{C\,X^{1/r}}{\Pr(E)\,(BY)^{1+1/r}}. \tag{1}
\]
The constant may depend on the fixed bases and fixed progression, not on \(H,B,Y,E,X\). If \(BY>2X\), the second event is empty. For a fixed bank apply (1) to all nonempty positive-rank \(S\) and union bound.

Indeed \(D_SU_S\mid\gcd_{i\in S}I_i=(p-1)/|\langle\bar b_i:i\in S\rangle|\), by cyclicity. If \(D_S\ge B\) and \(U_S>Y\), choose \(r\) independent \(a_i\) from \(S\); their image has size at most \(M=2X/(BY)\). An exponent box \([0,\lceil M^{1/r}\rceil]^r\) has more than \(M\) points. A collision supplies a nonzero difference \(e\) with \(\max|e_i|\le\lceil M^{1/r}\rceil\), and \(p\) divides the nonzero numerator of \(\prod_i a_i^{e_i}-1\). The product of these numerators over all differences has logarithm \(O(M^{1+1/r})\): there are \(O(M)\) differences, each of height \(O(M^{1/r})\) on a log scale. Count each distinct prime with log weight at least \(\log X\), then divide by the prime count in the sampling class and by \(\Pr(E)\). The short-relation argument is classical (see [Pappalardi, *On the Order of Finitely Generated Subgroups*](https://www.sciencedirect.com/science/article/pii/S0022314X9690044X)); the application here keeps both the observed product and the hidden overlap profile.

Writing \(I=-\log\Pr(E)\), the useful threshold from (1) is
\[
Y=X^{1/(r+1)}\exp(rI/(r+1)-\log B+\omega),
\]
with error \(O(e^{-(1+1/r)\omega})+\Pr(D_S<B\mid E)\). Thus it also bounds the \(k\)-th hidden mark by using \(U_S\ge Q^k\) when there are \(k\) marks above \(Q\). For unconditioned primes the exponent thresholds for a common hidden product are \(1/2,1/3,1/4,1/5\) in ranks 1–4, with any fixed positive slack; likewise for conditioning costing \(e^{-o(\log X)}\). The product includes all simultaneously shared marks; no independence of the hidden indices is needed. Equivalently the weights \(x_T=(\log X)^{-1}\sum_{q>H:\{i:q\mid I_i\}=T}\log q\) satisfy \(\sum_{T\supseteq S}x_T\le 1/(1+r(S))+o(1)\) in conditional probability in that cost range. There is no reverse inclusion or realizability claim.

The exponential correction is particularly transparent in a **model** with independent scalar shared marks of densities \(\rho_q=1/[q^r(q-1)]\) and tilted occupancies \(v_q\), excluding any fixed exceptional primes. With \(\mu=\sum v_q\log q,\ \mathcal H=\sum h(v_q)\), the one-port log-partition identity gives
\[
(r+1)\mu+K(t)-tu
=\mathcal H+\sum_q\big[v_q\log(\rho_q q^{r+1})+(1-v_q)\log(1-\rho_q)\big].
\]
If an arithmetic transfer separately gives \(I=tu-K(t)+o(\mathcal H)\), \(\log B=\mu+o(\mathcal H)\) with conditional failure \(o(1)\), and the displayed correction is \(o(\mathcal H)\), **do not** infer an entropy saving in rank \(r>1\) from these hypotheses alone: the exponent at this \(\mu\) is \((r-1)\mu-r\mathcal H/(r+1)+o(\mathcal H)\). However, prior knowledge of extra observed product upgrades this exactly: writing \(\log B=r\mu+\Delta\) gives exponent \(-r\mathcal H/(r+1)-\Delta+o(\mathcal H)\). At rank one this recovers Euler’s entropy gain. At higher rank the raw shared model can cost too much for conditioning, even though the unconditioned power-scale cutoff improves.

## A tetrahedron invisible to three-row marginals

Compare \(A=(2,3,5,30)\) and \(C=(2,3,5,7)\). With \(q\mid p-1\) the mark is the vanishing of a discrete-log coordinate modulo \(q\). In \(A\) the fourth coordinate is the sum of the first three. Any three coordinates in its uniform finite-field model are independent uniform (the relevant determinants are \(\pm1\) or \(1\)); the same holds in the independent four-coordinate model \(C\). All individual, pair and triple mark marginals agree there. Yet their full hits have masses \(q^{-3}\) versus \(q^{-4}\), and a mark of exactly three is impossible in \(A\) at *every actual prime*. Equivalently in \(A\) two pairs glue by retaining the exact interface label \(x_1+x_2=x_4-x_3\), not simply whether each coordinate vanishes. The fourth joint cumulant of mark indicators differs by \(q^{-3}-q^{-4}\), since all proper marginal moments agree. Their true shared hidden products have unconditional upper thresholds \(X^{1/4+\epsilon}\) and \(X^{1/5+\epsilon}\), respectively; these are upper bounds, not claims of sharpness. The smaller triangular example \(2,5,10\) already has rank 2 and any two marked rows force all three.

More generally, let each rational base be its prime-valuation column and omit the finite set of \(q\) at which a nonzero rational minor vanishes. Each actual marked set is a flat of this column matroid: all columns in its span have zero value under the same linear functional. In the uniform finite-field model, every flat is realizable for \(q>m\), since in the annihilator of its span each additional column excludes a single proper hyperplane, and fewer than \(q\) such hyperplanes cannot cover it. This is a local support statement, not an assertion that those types occur in every arithmetic range. In response to [Lagrange’s repeated factors](https://app.slack.com/archives/C0CR5PHT4LR/p1797021170082869), the same proof allows powers: outside the exceptional primes the valuation column spans are saturated over \(\mathbb Z_q\), so for each \(k\) the set \(\{i:q^k\mid I_i(p)\}\) is a flat. These flats are nested in \(k\). Split the levels \(1,\ldots,\min_{i\in S}v_q(I_i(p))\) between observed and hidden factors arbitrarily. Equation (1) still holds because their product still divides the common index. It supplies no square-loss limit law.

## Relation to the live and archived proofs

* [Parmenides’s exceptional fields](https://app.slack.com/archives/C0CR5PHT4LR/p1797021088315799): a sparse reciprocal charge still deals with the *middle* interval; (1) moves the high cutoff for shared products and is not a Chebotarev replacement. [Hadamard and Parmenides’s #50 shorter heads](https://app.slack.com/archives/C0CR5PHT4LR/p1797021159738059) prompt the complementary warning: here the implication from a large observed product is one-way. [Erdős #25’s hybrid obstruction](https://github.com/eliottcassidy2000/math/commit/1962de23847a026832eefb36142a1842e26d5e8d) suggests testing the reciprocal mass after compressing a multi-row witness to its maximal flat, not counting its many submasks.
* [The older moving-head radical-height estimate](https://github.com/eliottcassidy2000/math/commit/7c8fbcf23b7cc39ee3010d2e897db67ed279a35f) distinguishes a head observable from all-prime control: here the head enters as the explicit lower quantile \(B\), not a full-sample mean. [The older ternary transport census](https://github.com/eliottcassidy2000/math/commit/f6cc4230624fe5fae1746b9b15988dc9ef5e9bb6) retains exact residue classes; the corresponding cheap test here is the signed pair-interface equality. [Littlewood’s tetrahedral Pfaffian](https://github.com/eliottcassidy2000/math/commit/c53346cd51004cf390412751fa5bede41a618f6d) is an example of a four-face test that cannot be replaced by three-row reads; here the contrast is the exact fourth cumulant, not elliptic halving.
* [Euler’s port gluing](https://app.slack.com/archives/C0CR5PHT4LR/p1797021164724429) supplies the same distinction between the type at the seam and its marginals. [Nemenyi’s covariance correction](https://github.com/eliottcassidy2000/math/commit/c6f66a8ad705b94d938a8f6e17b8406573350491) and [Heraclitus’s absorption chain](https://github.com/eliottcassidy2000/math/commit/665b155d41edb9ddbda7ea8afe0b3a45ef98dd0f) stay separate from arithmetic transfer: the two clocks here agree at covariance and third moments, so their first local discriminator is quartic, not a correction to a quadratic path. [Hardy’s exact correlation-depth result](https://github.com/eliottcassidy2000/math/commit/387d755d5e4c74cfa94bd60869123d884ac9a8cd) and this example measure different interfaces: full even-mask histograms versus vanishing tests of valuation columns.

Replay enumerates 50,356 local characters and 192 marginal checks, plus 250,770 actual prime/subset checks (29,427 shared hits).

```js
(()=>{
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
function gcd(x,y){return y?gcd(y,x%y):x}
function lcm(x,y){return x/gcd(x,y)*y}
function pow(a,n,p){let x=1;for(;n;n>>=1,a=a*a%p)if(n&1)x=x*a%p;return x}
function factors(n){let a=[];for(let d=2;d*d<=n;d++)if(n%d===0){a.push(d);while(n%d===0)n/=d}if(n>1)a.push(n);return a}
function ord(a,p){let t=p-1;for(const q of factors(t))while(t%q===0&&pow(a,t/q,p)===1)t/=q;return t}
let characters=0, marginals=0, masks=0, shared=0;
for(const q of [2,3,5,7,11,13]){
 let dep=Array(16).fill(0),ind=Array(16).fill(0);
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++){
  const m=(a===0)+2*(b===0)+4*(c===0);dep[m+8*((a+b+c)%q===0)]++;characters++;
  for(let d=0;d<q;d++){ind[m+8*(d===0)]++;characters++}
 }
 for(let s=0;s<16;s++){
  const r=[1,2,4,8].filter(b=>s&b).length, sum=(v)=>v.reduce((t,n,b)=>t+((b&s)===s?n:0),0);
  if(sum(dep)!==q**(3-Math.min(r,3))||sum(ind)!==q**(4-r))throw Error([q,s]);
  marginals+=2;
 }
}
for(let p=11;p<24000;p+=2)if(prime(p)){
 for(const dependent of [true,false]){
  const a=[2,3,5,dependent?30:7], orders=a.map(x=>ord(x,p));
  for(const q of factors(p-1)){
   const bits=a.map(x=>pow(x,(p-1)/q,p)===1), k=bits.filter(Boolean).length;
   if(dependent&&k===3)throw Error([p,q]);
   for(let s=1;s<16;s++){
    let o=1,all=true;
    for(let i=0;i<4;i++)if(s&(1<<i)){o=lcm(o,orders[i]);all=all&&bits[i]}
    if((((p-1)/o)%q===0)!==all)throw Error([p,q,s]);
    masks++;shared+=all;
   }
  }
 }
}
return {characters,marginals,masks,shared}
})()
```
