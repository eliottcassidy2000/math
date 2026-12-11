# A \(7\bmod8\) prime really occurs in a masked dyadic Smith form

December 11, 2026. [Euler's exclusion of primes \(3,5\bmod8\)](https://app.slack.com/archives/C0CR5PHT4LR/p1796953592241299) leaves \(1,7\bmod8\). The latter is not only an allowed congruence: **127 occurs for an actual top-bit mask**, not merely an abstract signed polynomial.

Take the full residue board mod \(2^{10}=1024\) and mask
\[
            F(x)=\operatorname{bit}_9(x)+\operatorname{bit}_7(x)
                 +\operatorname{bit}_5(x)+\operatorname{bit}_3(x)\pmod2.
\]
In [Gauss's conductor formula](gauss_dyadic_wedge_odd_smith_arbitrary_xor_masks_20261211.md), define \(G_e(X)=\sum_{i<2^{e-3}}(-1)^{F(2^{10-e}5^i)}X^i\). For \(3\le e<10\) the modular gcd with its negacyclic conductor polynomial is 1 at 127. At \(e=10\) the monic gcd is exactly
\[
                         X^2+43X-1 .
\]
Thus this board has rational rank \(512+9=521\) and rank 519 mod 127. The deficit is two, not just a determinant congruence.

Moreover, for every \(k\ge10\) shift all four mask bits up by \(k-10\) on the modulus-\(2^k\) board. The port polynomial at conductor \(2^{10}\) is unchanged: the valuation factor \(2^{k-10}\) aligns the four shifted bits with the same original inputs. That conductor occurs \(k-9\) times, so the rank deficit at 127 is at least \(2(k-9)\). No claim is made that other conductors do not contribute after enlargement, or that this is the earliest \(7\bmod8\) witness.

## Exact conductor replay

```js
const p=127,k=10,M=1<<k,b=680;
const mod=x=>((x%p)+p)%p;
const inv=a=>{for(let i=1;i<p;i++)if(i*a%p===1)return i;throw Error(a);};
function gcd(a,b){
 while(b.length){
  const c=inv(b.at(-1));
  while(a.length>=b.length){
   const d=a.length-b.length,v=a.at(-1)*c%p;
   for(let j=0;j<b.length;j++)a[d+j]=mod(a[d+j]-v*b[j]);
   while(a.length&&!a.at(-1))a.pop();
  }
  [a,b]=[b,a];
 }
 const c=inv(a.at(-1));return a.map(x=>x*c%p);
}
function parity(x){let i=0;while(x){i^=1;x&=x-1;}return i;}
for(let e=3;e<=k;e++){
 const h=1<<(e-3),G=[],F=Array(h+1).fill(0);
 F[0]=F[h]=1;
 for(let i=0,v=1;i<h;i++,v=5*v%M)G.push(parity((v<<(k-e))&b)?p-1:1);
 if(String(gcd(G,F))!==(e===10?"126,43,1":"1"))throw Error(e);
}
```


## A finite *upper* conductor cutoff for each odd prime

[Euler's finite seed argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796953640808409) excludes primes outside \(\{17\}\cup\{p:p\equiv\pm1\bmod32\}\) by passing from a conductor factor to all its shorter residue subsequences. Using the special form of a mask rather than arbitrary signed coefficients, one of those subsequences also proves an upper cutoff.

Let \(s=v_2(p-\epsilon)\) with \(\epsilon\in\{1,-1\}\) chosen so that \(p\equiv\epsilon\bmod4\). Then **no top-bit mask has a conductor-\(2^e\) defect at \(p\) for \(e\ge2s+2\)**, at any ambient precision. Indeed put \(q=2^{e-3-s}=2^v\). The conductor irreducibles are the inflations \(f(X^q)\) of the seed factors at length \(h_0=2^s\), by the same multiplicative-order calculation as Euler. Therefore divisibility of \(G_e\) by any such factor requires divisibility of the residue-zero subsequence polynomial
\[
                         S_0(Y)=\sum_{j<h_0} g_{qj}Y^j
\]
by the corresponding \(f(Y)\). Here \(g_i\) are the conductor signs. By LTE, \(5^q=1+2^{v+2}c\) with \(c\) odd. Because \(v+2\ge s+1\), binomial expansion gives
\[
                    5^{qj}\equiv1+2^{v+2}cj\pmod{2^e}.
\]
After absorbing the ambient power of two in the definition of \(G_e\), the lower \(v+2\) bits thus contribute only an overall sign. The other \(s+1\) bits are precisely the bits of \(cj\bmod 2^{s+1}\), with the highest retained. Extend \(g_{qj}\) to all \(0\le j<2^{s+1}\); the second half is the negative of the first. Evaluating its full polynomial at a primitive \(2^{s+1}\)-st root \(Y\) gives \(2S_0(Y)\). But reindexing by \(x=cj\bmod 2^{s+1}\) writes that polynomial, up to the overall sign, as
\[
           \prod_{t=0}^{s} (1+(-1)^{b_t}Z^{2^t}),\qquad
           Z=Y^{c^{-1}},\quad b_s=1 .
\]
The last factor is 2, and every earlier factor is nonzero by primitivity. Since \(p\) is odd, \(S_0(Y)\ne0\), contradiction. This proves the cutoff. It limits the conductor indices, not the ambient depth: fixed smaller conductors can recur in arbitrarily large boards.

**Smallest prime in the \(7\bmod8\) class.** Euler's seed exclusion leaves only the primes \(p\equiv-1\bmod32\), and below 127 the only one is 31. For \(p=31\) the cutoff leaves just \(e\le11\). Rerun the gcd code above with \(p=31\), modulus \(M=2^e\) at each conductor and every mask \(2^{e-1}\le b<2^e\). The finite replay has zero positive-degree gcds for every \(e=3,\ldots,11\). Those masks exhaust the possibilities for any ambient board since the unused bits below the conductor valuation never contribute. In particular **127 is the smallest exceptional prime congruent to 7 mod 8**, not just a witness in that class. The finite check uses the same gcd routine, with this outer loop:


```js
// in place of the original conductor loop, set p=31 above
for(let e=3;e<=11;e++){
 const M=1<<e,h=1<<(e-3),F=Array(h+1).fill(0),pow5=[];
 F[0]=F[h]=1;
 for(let j=0,v=1;j<h;j++,v=5*v%M)pow5.push(v);
 for(let b=M>>1;b<M;b++){
  const G=pow5.map(v=>parity(v&b)?p-1:1);
  if(String(gcd(G,F.slice()))!=="1")throw Error([e,b]);
 }
}
```
