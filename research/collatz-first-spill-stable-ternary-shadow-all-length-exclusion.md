# A fresh rival at the first 110 spill must leave the stable ternary shadow

This extends the [marked 110 rail and ghost-five inverse](https://github.com/eliottcassidy2000/math/blob/5b52282aa60bd1ec06db15d6025bb0e5f5372606/research/collatz-fast-pair-finite-descent-atlas-ghost-five.md) and the [twenty-step dyadic–ternary receipt compiler](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-bidirectional-receipt-compiler-through-twenty.md). It upgrades a finite reverse-length exclusion to an all-length exclusion under an explicit **odd-depth** bound.

Let \(n=8^k m-5>0\), \(m\equiv1\bmod8\), \(m>0\). After k copies of 110 the first spill is \(y=(9^k m-5)/2\). A fresh reverse route has first step odd, since the original incoming edge at y is even. Suppose a fresh route of any finite length has h odd inverse moves. Then for **k≥133**, any such route ending at an integer below n must satisfy
\[
 h>2k+v_3(m).
\]
Thus a future smaller rival must leave the stable shadow of the exact spill. The conclusion does not exclude deeper routes, or meetings at a different point.

## The stable shadow is an actual inverse component

The route's inverse affine map is \((2^\ell y-B)/3^h\), with nonnegative integer B. If \(h≤2k+v_3(m)\), the marked \(y\) agrees with \(-5/2\) modulo \(3^h\); the very same word is integral from that shadow, including every prefix. Its first odd inverse step sends \(-5/2\) to \(-2\). Thereafter its magnitudes form a genuine backward path from 2 under the \(3x-1\) shortcut. This path has distinct positive positions \(X_0=2,X_1,\ldots\) and all are ≥2: a repeat or a visit to 1 would contradict the forward orbit \(2\to1\to1\). After the first step, each even inverse move multiplies magnitudes by two, and each odd inverse move multiplies by \((2/3)(1+1/(2X_i))\).

## Uniform harmonic debt, with an explicit constant

For any such finite backwards path let \(N_j=\#\{X_i≤2^j\}\). Applying \(j\) forward steps is injective except for at most its last j sites toward the root (which may hit 1). A seed \(x≤2^j\) whose length-j word has \(3^s≤2^{j-1}\) lands at most \(2^{j-1}\), because the affine carry on the minus rail is nonpositive. The length-j words specify distinct dyadic residues, so the roots of the exceptional words number at most \(E_j=\#\{w:3^{|w|_1}>2^{j-1}\}\), even inside this particular path. This gives
\[
 N_j-N_{j-1}≤E_j+j,\quad
 \sum_i \frac1{2X_i}≤\sum_{j≥1}\frac{E_j+j}{2^j}<14.
\]
For the last inequality, sum the first 300 binomial tails exactly (their normalized sum is \(<57/5\)). For the rest, \(3^5<2^8\) gives a threshold \(|w|_1>(5/8)(j-1)\); exponential Markov with tilt \(5/3\) bounds \(E_j/2^j\) by \((5/3)(97/100)^j\). Indeed \((4/3)/(5/3)^{5/8}<97/100\) by raising to the eighth power. The resulting tail is <1/10, and \(\sum j/2^j=2\). This count uses one path's distinctness rather than assuming generic parity along that path.

## Turning the bound into a no-rival test

Write \(a=2^\ell/3^h\), and let X be the final magnitude of the shadow route. The first move has multiplier \(2/3\) and shadow magnitude 2. The remaining extra multiplicative factor is a product of \((1+1/(2X_i))\) over odd inverse steps; it is at most \(e^{14}<2^{21}\). It follows that
\[
 X/a≤3\cdot2^{21},\qquad a≥1/(3\cdot2^{20}),
\]
using \(X≥2\). The marked route's actual endpoint is \(a(9^k m/2)-X\), and for k≥133 this is nonnegative and at least \(9^k m/(3\cdot2^{21})-2\). Since \(9^{133}≥3\cdot2^{21}8^{133}\), the endpoint is ≥\(8^k m-2>n\). This prices anything still in the shadow, even if the search is allowed arbitrarily many even moves.

## Exact arithmetic checks

```js
let row=[1n],sum=0n;
for(let j=1;j<=300;j++){
 row=Array.from({length:j+1},(_,s)=>(row[s]??0n)+(row[s-1]??0n));
 let k=0;while(3n**BigInt(k)<=(1n<<BigInt(j-1)))k++;
 sum=2n*sum+row.slice(k).reduce((u,v)=>u+v,0n);
}
if(5n*sum>=57n*(1n<<300n))throw Error("binomial head");
if(4n**8n*3n**5n*100n**8n>=3n**8n*5n**5n*97n**8n)throw Error("tilt");
if(5000n*97n**301n>=9n*100n**301n)throw Error("tail");
if(9n**133n<3n*(1n<<21n)*8n**133n)throw Error("horizon");

```
