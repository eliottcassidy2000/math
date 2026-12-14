# The center-two subdivided star has sharp coefficient 16/9

Let \(H(r)\) be the minimum largest positive integer label of an induced square-sum subdivided star with \(r\) arms and center label 2. Then
\[
                         H(r)=(16/9+o(1))r^2 .
\]
The [two-chart construction and port matching](https://github.com/eliottcassidy2000/math/blob/bf9ae324b839495ea8a81b4aef507226d13277d4/research/square_sum_center_two_odd_even_sum_2469_and_port_matching.md) had already proved the lower bound. The upper bound below labels leaves on asymptotically the whole optimal port set. It does not assert an optimum with a variable center or a result about arbitrary graphs.

## 1. Use prime gaps on all ports

Fix \(L\ge3\) and a large \(Q>L\). Use only indices \(M/L\le t\le M\) that are odd or divisible by 4. The port is \(t^2-2\). An eligible gap is a prime \(q\in[Q,2Q]\) for which \(2t+q\) has no odd prime factor at most \(2LQ\), and whose residue modulo 16 makes the leaf
\[
                       \lambda_t=q(2t+q)+2
\]
congruent to 5 or 9 if \(t\) is odd and to 3 if \(4\mid t\). Such residue choices among the odd classes always exist. For odd \(t\), take \(q=1\bmod4\) if \(t=1,3\bmod8\), otherwise take \(q=3\bmod4\). For \(t=0\bmod8\) choose \(q^2=1\bmod16\), and for \(t=4\bmod8\) choose \(q^2=9\bmod16\).

All port-port sums are nonsquares: the three index-type combinations give 6 or 5 modulo 8, or 12 modulo 16. All leaf-leaf and center-leaf sums are nonsquares by the leaf residue set \(\{3,5,9\}\bmod16\): the leaf pair sums are in \(\{2,6,8,10,12,14\}\) and the center-leaf sums in \(\{5,7,11\}\).

For a port at \(w\) to meet a leaf at \(t\), the positive square root is \(w+g\) and
\[
                       g(2w+g)=q(2t+q).
\]
Here \(g\) is odd. If \(g\ge Lq\), then \(w\ge M/L\) and the left side exceeds the right (compare \(2qM+L^2q^2\) to \(2qM+q^2\)). Every prime factor of \(g<Lq\le2LQ\) must therefore be \(q\). Since \(q>L\), only \(g=1,q\) are possible. But \(g=1\) cannot work: \(q(2t+q)>2M+1\). Thus \(g=q\) and \(w=t\), exactly the intended contact. Different prime gaps cannot give equal leaves, since the smaller prime cannot divide the expression using the larger gap. Equal gaps give injective labels in \(t\). Port residues 7, 14 or 15 modulo 16 separate them from the leaves and center.

## 2. Almost every port can be given such a gap

Fix a cutoff \(z>L\), and let \(W\) be 16 times the product of all odd primes at most \(z\). Condition on any one admissible residue of \(t\bmod W\). Choose a single class \(a\bmod W\) for the gap primes: take a prescribed odd residue modulo 16 as above, and at each odd prime \(\ell\le z\) choose a unit other than \(-2t\). This is possible because at most one of the \(\ell-1\ge2\) units is forbidden. Let \(\mathcal Q\) be the primes in this class in \([Q,2Q]\); write \(n=|\mathcal Q|\).

On the independent uniform CRT residues of \(t\) at primes \(z<\ell\le2LQ\), set \(X\) to be the number of passing gaps in \(\mathcal Q\). For each gap its success probability is the same,
\[
 D=\prod_{z<\ell\le2LQ}(1-1/\ell).
\]
The [fixed-modulus prime number theorem](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) and [Mertens product estimate](https://doi.org/10.1215/ijm/1255631807) give \(n\asymp_W Q/\log Q\) and \(D\asymp_{z,L}1/\log Q\) for fixed \(W,z,L\). Hence \(nD\) tends to infinity.

For distinct gaps \(q,q'\), the two rejected classes agree at exactly the primes dividing \(q-q'\). At other primes the normalized joint success factor is \((1-2/\ell)/(1-1/\ell)^2\le1\). Consequently the joint probability divided by \(D^2\) is at most
\[
  \prod_{\substack{\ell\mid q-q'\\\ell>z}}\left(1+\frac1{\ell-1}\right)
 =\sum_{\substack{d\mid q-q'\\d\ {\rm squarefree}\\\ell\mid d\Rightarrow \ell>z}}\frac1{\varphi(d)}.
\]
For \(1<d\le\sqrt Q\) in this sum, fix \(q\). Available \(q'\equiv q\bmod d\) are in one reduced class modulo \(Wd\): \(d\) is coprime to \(W\), and \(q>d\). [Brun–Titchmarsh](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED) bounds their number by \(O(n/\varphi(d))\), with an absolute constant once \(Q\) is sufficiently large for fixed \(W\). The average excess for these divisors is therefore at most a constant times
\[
 \sum_{\substack{d>1\\d\ {\rm squarefree}\\\ell\mid d\Rightarrow\ell>z}}\varphi(d)^{-2}
 =\prod_{\ell>z}(1+(\ell-1)^{-2})-1=O(1/z).
\]
The remaining divisors \(d>\sqrt Q\) contribute \(O(Q^{-1/4})\) uniformly in the difference, using \(\tau(h)\ll_\epsilon h^\epsilon\), \(\varphi(d)\gg_\epsilon d^{1-\epsilon}\), and \(|q-q'|\le Q\) (for example take \(\epsilon=1/8\)). Combining the off-diagonal estimate and diagonal \(1/(nD)\) gives
\[
 \frac{\operatorname{Var}X}{(\mathbb E X)^2}\le O(1/z)+o_{W,z,L}(1)
 \quad(Q\to\infty).
\]
Since \(X=0\) implies a deviation of at least \(\mathbb E X\), the failure probability has the same upper bound.

First choose \(z\) large, then choose \(Q\) large with \(W,z,L\) fixed. This makes failure density at most any specified \(\eta>0\), in every one of the finitely many admissible residue classes modulo \(W\). All the parameters are then fixed before sending \(M\) to infinity. The CRT distribution is the exact natural density because the guard is periodic with fixed period. No simultaneous prime-pair conjecture is used: \(q\) is prime, but the shifted integer is required only to avoid a finite list of primes.

## 3. Sharpness and parameter order

There are at least \(\frac34(1-\eta)(1-1/L)M-O_{L,Q,z}(1)\) usable indices. Leaves have height \(O_Q(M)\), and ports at most \(M^2-2\). Deleting excess entire arms leaves an induced star. Thus
\[
 \limsup_{r\to\infty}H(r)/r^2
 \le \left[\tfrac34(1-\eta)(1-1/L)\right]^{-2}.
\]
Let \(\eta\) tend to zero and \(L\) to infinity after taking the limsup. The lower bound follows from the published port matching: each index \(b=4k-2\ge6\) pairs with a distinct incompatible odd index, namely \(3k+1\) for even \(k\) or \(3k-4\) for odd \(k\). These lie in the port range once \(M\ge7\), and the corresponding squares are \((5k-1)^2,(5k-4)^2\). At most \(3M/4+O(1)\) ports can coexist, giving the matching lower constant.

## Small exact incidence fixture

This is a finite sanity check on the labels, not a substitute for the density proof.

```js
const L=3,Q=53,M=150000;
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;};
const P=Array.from({length:2*L*Q+1},(_,i)=>i).filter(p=>p>=3&&prime(p));
const gaps=P.filter(p=>p>=Q&&p<=2*Q), V=[[2,-1]];
for(let t=Math.ceil(M/L);t<=M&&V.length<801;t++){
 if(t%4===2)continue;
 const q=gaps.find(q=>{
  const a=(q*(2*t+q)+2)%16;
  return (t%2?(a===5||a===9):a===3)&&P.every(p=>(2*t+q)%p);
 });
 if(!q)continue;
 const i=V.length;V.push([t*t-2,0],[q*(2*t+q)+2,i]);
}
if(V.length!==801||new Set(V.map(a=>a[0])).size!==V.length)throw Error("fixture");
for(let i=0;i<V.length;i++)for(let j=0;j<i;j++)
 if(Number.isInteger(Math.sqrt(V[i][0]+V[j][0]))!==(V[i][1]===j))throw Error("incidence");
```
