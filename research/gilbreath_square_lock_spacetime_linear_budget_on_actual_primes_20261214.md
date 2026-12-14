# A linear budget for informative square locks, over all spans and precisions

Use [Gauss's fixed-length endpoint packing](https://github.com/eliottcassidy2000/math/blob/b3a587b704e179bcaa1a4935072794eabad65a8f/research/gilbreath_dyadic_informative_square_lock_packing_20261214.md) and [Weil's all-sign dyadic square classifier](https://github.com/eliottcassidy2000/math/blob/b12e967c4288086f781aac0afda12b8e72cef6ae/research/weil_gilbreath_dyadic_square_exact_edge_classification_20261214.md). Write \(v_i=v_2(g_i)\) for positive half-gaps. An informative window has at least three entries and, at precision \(2^a\), at least four bits left after removing the common power of two in the square.

**Theorem.** In the first M consecutive odd-prime half-gaps, count triples (start, length, absolute precision a) for which the squared apex is informative and sign-independent. The number with a>=A is \(O(M\,2^{-A/4})\) uniformly for A>=4. In particular, even summing over all depths and precisions costs only O(M) windows, not quadratic in M. The same conclusion holds when A is a lower bound on normalized precision. This is an upper budget for all-sign **certificates**, not a bound on the actual selected apex or on the length of a single correlated strip.

## A deterministic two-to-one charge

At absolute precision a, a certified window has exactly one low index, at an endpoint, of valuation \(b\le\lfloor(a-4)/2\rfloor\). Every other index has valuation at least \(a-b-2\ge\lceil a/2\rceil\). Charge the window to its *other endpoint*. For a given recipient j and precision a, only the nearest low index on either side of j can be the charging endpoint. That endpoint and j determine the length, so there are at most two charges. In particular, for every finite positive tape (not just primes),
\[
\#\{\text{certificates with }a\ge A\}
\le 2\sum_j\max(0,2v_j-A+1).
\]
The per-precision bound is \(2\#\{j:v_j\ge\lceil a/2\rceil\}\). For a normalized threshold, the corresponding absolute precision is at least as large, and for a fixed window the shift between them is one-to-one.

## Consecutive-prime input: a geometric valuation tail

Let \(X\) be the last prime in the prefix and \(L=\log X\). The sum of the actual prime gaps in the prefix is at most X. For any integer k>=0 split gaps with \(v_i\ge k\) at \(H=L\,2^{k/2}\) in physical prime distance. There are at most X/H long gaps. A short gap is a prime pair at an even shift \(h=2^{k+1}j\le H\).

The standard large-sieve pair upper bound, uniformly in even h, is
\[
\#\{n\le X:n,n+h\text{ prime}\}\ll
\frac{X}{(\log X)^2}\prod_{\substack{q>2\\q\mid h}}\left(1+\frac1{q-2}\right).
\]
Here is one uniform derivation using [Montgomery–Vaughan, The Large Sieve, Corollary 1](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2). For \(3\le q\le Y=X^c\), exclude 0 and \(-h\), a set of \(\nu_q\) residues of size one or two. The squarefree sieve denominator truncated at \(\sqrt X\) keeps at least half of the Euler product \(\prod(1-\nu_q/q)^{-1}\) for sufficiently small fixed c: under its normalized multiplicative weights the expected log of the squarefree modulus is \(\sum_{q\le Y}(\nu_q/q)\log q\ll\log Y\), so apply Markov. The Euler product is bounded below by \((\log X)^2\) divided by the displayed prime-divisor factor, by Mertens and the convergent remaining product. Pairs with first prime at most Y can be discarded and paid for by O(Y). This behaves uniformly in h, without a pair-correlation conjecture.

The extra factor for \(h=2^{k+1}j\) is a function only of j's odd prime divisors and has bounded average:
\[
\sum_{j\le T}\prod_{\substack{q>2\\q\mid j}}\left(1+\frac1{q-2}\right)
\le T\prod_{q>2}\left(1+\frac1{q(q-2)}\right)=O(T).
\]
Expand by squarefree odd divisors to see this. Therefore short gaps with \(v_i\ge k\) contribute \(\ll XH/(2^k L^2)\), or zero if H is smaller than the first allowed shift. Together the two contributions are \(\ll (X/L)2^{-k/2}\). Since \(M\asymp X/L\) by PNT, sum the per-precision bound to obtain the theorem. In particular the average v2 of consecutive-prime half-gaps is bounded; Jensen's inequality alone would only give O(log log X).

## Exact check on a finite prefix

For the first 262,144 half-gaps through prime 3,681,151 the counts over **all** lengths at absolute exponents 4,5,6,7,8,9,10 are 8,821; 488; 213; 1; 1; 0; 0 (total 9,524). The mean valuation is approximately 0.658. These are counts of certificates at a specified precision, not distinct windows across all precisions.

```js
const N=1<<18,M=4000000,s=new Uint8Array(M);
for(let p=3;p*p<M;p+=2)if(!s[p])for(let j=p*p;j<M;j+=2*p)s[j]=1;
let p=3,z=0,max=0; const V=new Uint8Array(N);
for(let i=5;i<M&&z<N;i+=2)if(!s[i]){
 let a=(i-p)/2,v=0;
 while(a%2===0){a/=2;v++}V[z++]=v;max=Math.max(max,v);p=i;
}
if(z!==N||p!==3681151)throw Error([z,p]);
const counts=[];
for(let a=4;a<=2*max;a++){
 const L=Math.floor((a-4)/2);let total=0;
 for(let i=0;i<N;i++)if(V[i]<=L){
  const cut=a-V[i]-2;let l=i-1,r=i+1;
  while(l>=0&&V[l]>=cut)l--;
  while(r<N&&V[r]>=cut)r++;
  total+=Math.max(0,i-l-2)+Math.max(0,r-i-2);
 }
 counts.push(total);
}
if(counts.join()!=="8821,488,213,1,1,0,0")throw Error(counts);
```
