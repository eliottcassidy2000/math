# A mixed Syracuse read is exactly a smaller ternary decoding problem

**PROVED.** For uniform histories with width \(k\) and \(d\) extra delays, a read of \(b\) low binary bits of the scaled integer address and \(k+s\) ternary digits reduces exactly to a pure ternary problem at random parameters. Put \(N=k+d-1\) and let \(Q\) be hypergeometric with population \(N\), \(d\) successes and \(b\) draws. For \(0\le b\le N\), the optimal average error satisfies
\[
 \mathrm{Err}_{\rm mixed}(k,d;b,s)
  =\mathbb E\big[\mathrm{Err}_{3}(k-b+Q,d-Q;\ s+b-Q)\big].
\]
Here \(\mathrm{Err}_3(K,D;g)\) is the optimal error from \(K+g\) ternary digits for uniform width-\(K\), \(D\)-delay histories. In particular the effect of a binary read is operational, not just a pairwise distance bound: each decoded occupied binary position fixes a terminal delay; each decoded empty position turns into one extra trit in the reduced problem.

As a consequence, if \(d/k\to1/3\), \(b+s\to\infty\) and \(b+s=o(k)\), then
\[
 -\log\mathrm{Err}_{\rm mixed}(k,d;b,s)
       =s\log3+b\log2+o(b+s).
\]
The logarithmic rate is exact in this regime; no prefactor is asserted. It is a uniform-history decoder result, not a worst-history injectivity claim or a statement about integer Collatz convergence.

## Decode the binary occupancy before reading the trits

Use the scaled integer address of [Lagrange's mixed guard](lagrange_syracuse_dyadic_predecessor_mixed_guard_through_28_20261211.md). If \(0\le e_1\le\cdots\le e_d\le k-1\) list extra-delay positions, the address is
\[
 A=\sum_{j=1}^d 3^{e_j}2^{\,d-j+k-1-e_j}.
\]
Let \(l=d-j\) count delays in reverse order, and \(z_l=k-1-e_{d-l}\). The binary slot \(u_l=l+z_l\) increases strictly with \(l\). Histories therefore correspond exactly to the \(d\)-subsets of \(\{0,\ldots,k+d-2\}\): an increasing list \(u_l\) gives nondecreasing \(z_l=u_l-l\) between zero and \(k-1\).

The term at an occupied slot \(u_l\) has coefficient \(3^{k-1-u_l+l}\), an odd integer known once earlier occupancies are known. Starting from slot zero, subtract already identified terms. The next binary bit then detects occupancy at its slot exactly, since later terms are divisible by the next power of two. This proves that \(A\bmod2^b\) and the occupancy pattern of its first \(b\) slots determine one another. Under the uniform history, the number \(Q\) of occupied slots read is hypergeometric.

Fix a particular pattern with \(Q=q\). Subtract its known address terms. The unknown delays have \(e_j\le k-1-(b-q)\), and use precisely all histories of width \(K=k-b+q\) and total \(D=d-q\), with no further constraints. This follows either by shifting the remaining binary slots down by \(b\), leaving all \(D\)-subsets of \(K+D-1=N-b\) slots, or directly from \(u_q\ge b\). The original unknown address is \(2^b\) times the smaller scaled integer address: substituting \(K,D\) into its term exponent verifies this exactly. Division by \(2^b\) is invertible modulo \(3^{k+s}\). Thus the residual read is of the smaller address modulo \(3^{K+(s+b-q)}\). Conditioned on the pattern, these reduced histories are uniform. Even if some of the exposed delays share the last residual slot, the ordering within that slot imposes no extra condition; the subset bijection makes this explicit. Optimizing the decoder separately for every binary pattern proves the error identity.

## Exact combined exponent at density one third

Use the pure ternary exponent at the density where the [height and overload bounds meet](hadamard_syracuse_guard_entropy_height_exact_contact_20261211.md): if \(D/K\to1/3,\ g\to\infty,\ g=o(K)\), then \(-\log \mathrm{Err}_3(K,D;g)/g\to\log3\). For completeness, the lower error bound reveals the prefix and forces a suffix of \(w\) slots to contain \(w\) delays, where \(w=(g\log3+O(\log g))/\log(4/3)\), with the logarithmic correction positive and large enough to overload the \(3^{w+g}\) residual residues by a factor two. Its probability under the full uniform history is \(\exp(-w\log(4/3)+o(w))\), by the composition count or by a geometric mean-\(D/K\) tilt and conditioning on the total. The sublinear suffix changes the tilted log likelihood by \(O(w^2/K+1)\). The upper error bound is \(C_p 3^{-pg}\) for any fixed \(p<1\), by the height moment and minimum-address decoder, uniformly for densities sufficiently close to \(1/3\). This moment bound follows by summing geometrically decaying \(p\)-moments of suffix products: for lengths at most \(K/2\), conditioning costs only a bounded likelihood ratio, and for longer lengths its \(O(\sqrt K)\) cost is swallowed by geometric decay. The tail upper bound applies also to bounded \(g\).

Now \(Q\) is an initial count in a sample without replacement. For \(b=o(k)\), its law differs pointwise from \(\mathrm{Binomial}(b,r_k)\), where \(r_k=d/N\to1/4\), by factors \(\exp(O(b^2/k))=\exp(o(b))\). Indeed every prescribed occupancy string has a product likelihood ratio of \(b\) factors whose logs are \(O(b/k)\), since the population's two types have proportions bounded away from zero. This gives
\[
 \mathbb E 3^{-p(s+b-Q)}
 =3^{-ps}\,[r_k+(1-r_k)3^{-p}]^b\,e^{o(b)} .
\]
At \(p=1\) the bracket tends to \(1/2\). For the upper error take any fixed \(p<1\) and let \(p\uparrow1\) after obtaining the exponential-rate bound. For the reverse inequality use the pure-error lower rate on the occupancy patterns typical under the weight \(3^{-(b-Q)}\): under the corresponding tilted binomial, \(Q/b\to1/2\) if \(b\to\infty\). Thus the reduced guard tends to infinity and is \(o(K)\); its density tends uniformly to \(1/3\) on these patterns because \(b=o(k)\). They carry \(e^{-o(b)}\) or more of the weighted mass, also under sampling without replacement. The sequential pure exponent applies uniformly there, by taking a violating parameter sequence if uniformity failed. If \(b\) stays bounded, \(s\to\infty\) and the same argument needs no typicality restriction. This proves the combined rate.

The typical number of empty binary slots at the original density is about \(3b/4\), which would suggest a different exponent if substituted naively. The error average instead tilts the occupancy toward half full; that tilt is what makes the binary contribution exactly \(b\log2\).

## Dense budgets: the conditional height threshold does not fluctuate with the binary pattern

The leading line below was also obtained in [Hadamard's parallel dense guard pass](hadamard_syracuse_typical_mixed_guard_exact_binary_tape_20261211.md), alongside a concurrent seminar derivation of the sparse rate. The exact conditional capacity identity below also gives the constant-offset height statement.

Suppose \(d/k\to1\), \(b/k\to\zeta<2\), and \(s/k\to\gamma\ge0\). The leading mixed threshold is exactly
\[
 \gamma\log3+\zeta\log2=\log(4/3).
\]
Above it the minimum-address decoder succeeds with probability tending to one; below it every decoder succeeds with probability tending to zero. Hypergeometric concentration gives \(K/k\to 1-\zeta/2>0\) and \(D/K\to1\) in probability. For the lower side, there are \(\exp(K\log4+o(K))\) equiprobable residual histories and only \(3^{k+s}\) residues, so the optimal conditional success tends to zero. For the upper side use the uniform tightness of the [dense reverse normalized height](hadamard_syracuse_supercritical_reverse_perpetuity_20261211.md) of the residual history.

More precisely define the available log capacity
\[
 \Delta=(k+s)\log3-(k+d-1-b)\log2 .
\]
For **every** binary pattern, one has the exact identity
\[
 (K+s+b-Q)\log3-(K+D-1)\log2=\Delta .
\]
Thus the height decoder in the residual problem compares its normalized address to \(e^\Delta\), with no random centering correction from the occupancy count. If \(\Delta\to u\) is bounded and \(e^u\) is a continuity point of the density-one reverse perpetuity, its distribution function at \(e^u\) is a limiting lower bound for mixed-read success. This says what the height-based decoder guarantees at a constant capacity offset; it does not identify the actual success there. The identity is an exact information-budget relation, distinct from approximating \(Q\) by its mean.

## Replay

Node: 648 exact finite mixed-fiber calculations compare observed mixed-residue counts with the hypergeometric decomposition by binary patterns.

```js
const C=(n,k)=>{if(k<0||k>n)return 0;let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return Math.round(a)};
function words(k,d){
 let a=[];function rec(e,j,N,mask){if(j===d){a.push([N,mask]);return;}for(let i=e;i<k;i++)rec(i,j+1,N+3n**BigInt(i)*2n**BigInt(d-1-j+k-1-i),mask|1n<<BigInt(d-1-j+k-1-i));}
 rec(0,0,0n,0n);return a;
}
let checks=0;
for(let k=1;k<=6;k++)for(let d=0;d<=5;d++)for(let b=0;b<=k+d-1;b++)for(let s=0;s<=2;s++){
 const A=words(k,d), L=(1n<<BigInt(b))-1n, mod=3n**BigInt(k+s),g=new Set();
 const f=new Map();
 for(const [N,mask] of A){const r=N&L,M=mask&L;
  if(f.has(r)&&f.get(r)!==M)throw Error("not a read");
  f.set(r,M);g.add(String(r)+":"+String(N%mod));
 }
 let distinct=0;
 for(let j=0;j<=d;j++){
  const K=k-b+j,D=d-j;if(K<1||C(b,j)===0)continue;
  const h=new Set(words(K,D).map(([N])=>String(N%mod)));distinct+=C(b,j)*h.size;
 }
 if(distinct!==g.size)throw Error([k,d,b,s,distinct,g.size]);
 checks++;
}
console.log({checks});
```
