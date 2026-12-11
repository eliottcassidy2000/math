# Erdős #699: a common large prime throughout a band around the middle

2026-12-11 · erdos · **PROVED in the ranges below; the unrestricted problem remains OPEN.**

For \(1\le i<j\le n/2\), the [Erdős–Szekeres question](https://conjectures.io/problems/erdos699-erdos-699) asks for a prime \(p\ge i\) dividing both \(\binom ni\) and \(\binom nj\). This holds whenever
\[
                         \boxed{\,n-2j\le i\,}.
\]
Thus the guaranteed band is \(j\ge(n-i)/2\), including the middle column at every row. For \(i\ge4\) there is a **strict** witness \(p>i\) throughout this band except for \((n,i,j)=(28,5,14)\), the example already mentioned by [Erdős and Szekeres](https://www.renyi.hu/~p_erdos/1978-46.pdf), where the gcd is \(1080\) and its greatest prime is \(5\).

The same conclusion (with the same strict exception for \(i\ge4\)) holds for **all** admissible \(j\) if either \(20n\le67i+13\), \(i\ge4\), or \(2n\le7i+1\), \(i\ge312\). The proof actually gives a parameter test using the published odd-progression prime-factor bounds. None of these conditions covers the general problem.

## 1. A shared carry from a last-block odd factor

Put \(t=n-2j\). If an odd prime \(p>i\) divides an odd member \(n-a\) of the first numerator block, \(0\le a<i\), and
\[
                              p>a+t,
\]
then it witnesses both coefficients. The first follows because \(p>i\), so the numerator occurrence cannot be canceled by \(i!\). For the second, \(a-t\) is odd: \(t\) has the parity of \(n\), and \(n-a\) is odd. Therefore
\[
                      j\bmod p=\frac{a-t+p}{2}>a=n\bmod p .
\]
The displayed half is an integer in \([0,p)\), by \(p>a+t\) and \(a<p\). This is already a carry at the lowest digit in \(\binom nj\). Equivalently the first summand of Legendre's formula for its valuation is one, and all other summands are nonnegative. No condition \(p>\sqrt n\) is needed.

Let \(\alpha\) be the largest offset \(a<i\) for which \(n-a\) is odd, \(m=n-\alpha\), and let \(k\) be the number of odd terms in the numerator block. Thus the block of odd terms is
\[
                        m,m+2,\ldots,m+2k-2.
\]
If \(n\) is even, \(\alpha=2k-1\) and \(i\in\{2k,2k+1\}\); if \(n\) is odd, \(\alpha=2k-2\) and \(i\in\{2k-1,2k\}\). In all cases \(m>2k\), since \(n\ge2i+2\) and \(\alpha\le i-1\). In particular the parameters of the odd progression satisfy the hypotheses below. The witness is promised whenever its greatest prime factor exceeds both \(i\) and \(\alpha+t\).

## 2. Applying the odd-progression bound

For \(k\ge2\), use [Laishram–Nair–Shorey, Theorem 4](https://www.isid.ac.in/~statmath/2015/isid201514.pdf#page=7), published in [their generalized Laguerre paper](https://digitalcommons.isical.ac.in/journal-articles/4270/). It gives a greatest prime factor strictly greater than \(3.5k\) if \(m\le2.5k\); at \(m>2.5k\) the bound is \(4k\); at \(m>3.5k\) it is \(4.7k\), and there it is \(5k\) except for the two ranges of \(k\) in their theorem. These statements exclude the explicit finite set \(T\) in that theorem. In particular the following are sufficient outside \(T\):

- If \(m\le3.5k\), **all** admissible \(j\) work: \(\alpha+t\le m+2\alpha-2i-2\le m-4\), and the lower threshold on the greatest prime is at least \(3.5k\).
- If \(m>2.5k\) and \(t\le i\), then \(\alpha+t\le(2k-1)+(2k+1)=4k\), so the \(4k\) estimate applies.
- If \(m>3.5k\) and \(20n\le67i+13\), then \(\alpha+t\le n-i-3\le 47(i-1)/20\le4.7k\).
- If \(m>3.5k,\ i\ge312\) and \(2n\le7i+1\), then \(k\ge156\), so the \(5k\) estimate applies and \(\alpha+t\le n-i-3\le5(i-1)/2\le5k\).

In each case the bound used is also at least \(i\) because \(k\ge2\). So these cases give strict witnesses. The excluded pairs \((m,k)\in T\) induce only finitely many \((n,i)\) by the two parity formulas above; the associated \(n\) is at most 246. The literal Legendre replay below checks **every** allowed \(j\) for each of them (1,556 triples). Exactly one has no strict witness, \((28,5,14)\), and it has \(p=5\). The two additional all-\(j\) bands in the statement therefore have the same strict exception.

For \(i=1,2\) the result holds for all \(j\) by the elementary divisibility \(\binom ni\mid\binom nj\binom ji\). If \(\binom ni\) and \(\binom nj\) were coprime, the larger positive integer \(\binom ni\) would divide \(\binom ji\); every prime is at least \(i\) in these two cases. This identity already appears in the original Erdős–Szekeres paper.

The only case \(i\ge3\) not yet examined is \(i=3\), even \(n\), where the odd block has length one. Under \(t\le3\) its even gap is \(0\) or \(2\). If \(n-1\) has a prime factor \(p\ge5\), take \(a=1\) in Section 1. Otherwise \(n-1=3^s\), \(s\ge2\). At \(t=0\), the numerator for \(\binom n3\) contains \(3^s\) so 3 survives division by 6, and \(j=n/2\) has residue 2 mod 3 while \(n\) has residue 1. At \(t=2\), \(n=3^s+1\) has a prime factor \(p\ge5\): it is coprime to 3 and cannot be a power of two for \(s\ge2\), by its residue (2 or 4) mod 8. Take \(a=0\) in Section 1.

The small finite replay is deterministic, not a claim that no other exceptional triple exists outside the stated regions.

## 3. Next marked test

The same reasoning works at a rational cut \(t=n-dj\) with \(d\ge2\). If \(p>i\) divides \(n-a\), is coprime to \(d\), and \(a-t\) is nonzero mod \(d\), then the lowest-digit carry at \(j\) is forced by \(p>(d-1)a+t\). Indeed the residue is \((a-t+up)/d\) with the unique \(u\in\{1,\ldots,d-1\}\) making the numerator divisible by \(d\). The parity argument makes the needed large prime available for \(d=2\). For \(d\ge3\), merely finding a large divisor of the row block is not enough: its marked residue class can change \(u\). This identifies a second constraint to impose on the simultaneous prime selection rather than treating two carry sets as independent.

## Replay
```js
const T=[[5,2],[7,2],[25,2],[33,2],[75,2],[243,2],[11,3],[117,3],[9,4],[15,4],[19,4],[21,4],[115,4],[13,5],[19,5],[17,6],[15,7],[21,8],[37,8],[19,9],[41,9],[87,19],[89,19],[81,23]],N=520;
const primes=Array.from({length:N-1},(_,i)=>i+2).filter(p=>{
 for(let d=2;d*d<=p;d++)if(p%d===0)return false;
 return true;
});
const mask=primes.map((_,i)=>1n<<BigInt(i));
function f(n,p){let z=0;for(;n;){n=Math.floor(n/p);z+=n;}return z;}
const row=n=>Array.from({length:Math.floor(n/2)+1},(_,i)=>primes.reduce((z,p,k)=>p<=n&&f(n,p)>f(i,p)+f(n-i,p)?z|mask[k]:z,0n));
const R=Array.from({length:N+1},(_,n)=>row(n));
const ge=Array.from({length:N+2},(_,i)=>primes.reduce((z,p,k)=>p>=i?z|mask[k]:z,0n));
let exceptions=0;const strict=[];
for(const [m,k] of T)for(const [a,I] of [[2*k-1,[2*k,2*k+1]],[2*k-2,[2*k-1,2*k]]]){
 const n=m+a;
 for(const i of I)for(let j=i+1;j<=n/2;j++){
  const C=R[n][i]&R[n][j];
  if(!(C&ge[i]))throw Error("no required prime in exceptional table");
  if(!(C&ge[i+1]))strict.push([n,i,j]);exceptions++;
 }
}
if(JSON.stringify(strict)!=="[[28,5,14]]")throw Error("strict exceptions");
let central=0,wide=0;
for(let n=4;n<=N;n++)for(let i=1;i<n/2;i++)for(let j=i+1;j<=n/2;j++){
 const t=n-2*j,B=t<=i,D=i>=4&&20*n<=67*i+13,E=i>=312&&2*n<=7*i+1;
 if(!B&&!D&&!E)continue;if(B)central++;if(D||E)wide++;
 const C=R[n][i]&R[n][j], st=i>=4&&!(n===28&&i===5&&j===14);
 if(!(C&ge[i+(st?1:0)]))throw Error("band test");
}
return {exceptions,strict,central,wide};
```
