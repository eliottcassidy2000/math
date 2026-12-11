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
