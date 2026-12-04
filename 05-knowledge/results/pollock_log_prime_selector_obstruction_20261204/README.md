# An unconditional logarithmic lower bound on Pollock's scale-prime search

This is a limit of the [target-prime construction](../pollock_sparse_scale_primes_20261204/README.md), not a counterexample to the seven-octahedral conjecture. Keep either of the existing windows \(A\le N/T^3\le B\) and required residue \(T\equiv t\bmod5\) for a fixed target residue \(N\bmod5\). A prime is usable when \(2u^3+u-3N\) has a simple root modulo \(p\).

**Theorem.** In that residue there are infinitely many \(N\) for which every \(T=2^k p\), \(k\ge0\), \(5<p\le C\log N\), fails if
\[
 C<\frac4{(B/A)^{1/3}-1}.
\]
Failure here means not in the window/residue, or *no root at all*. This proves a logarithmic obstruction with \(C=267\) on the hard residues \(\pm2\bmod5\), and \(C=303\) on \(0,\pm1\bmod5\). It is compatible with the earlier conditional \(O((\log N)^2)\) guarantee.

Choose small \(\delta,\eta>0\) with \(C(w-1)(1+\eta)<4\) and \(w(1+\eta)<2\), where \(w=((1+\delta)B/A)^{1/3}\); both windows have \(w<2\) for small \(\delta\). In the target block \([Y,(1+\delta)Y]\), the possible primes for a fixed \(k\) lie in the common enlarged band \([l,wl]\), \(l=(Y/B)^{1/3}/2^k\), and exactly one reduced residue class modulo 5 can work. Write \(P=C\log((1+\delta)Y)\). Choose growing \(Y=Y_k\) so the lower edge of one band satisfies \(l=(1+\eta+o(1))P\). For example take \(Y_k=B((1+\eta)C(3k\log 2)2^k)^3\), rounded if desired. The first included band below \(P\) is then the one with lower edge \(l/2\), and all smaller bands form a geometric series with total length at most \((w-1)l\). Bands whose entire length lies below 6 can be ignored.

By the prime number theorem in the fixed residue classes modulo 5, the logarithm of the product of all candidate primes is at most \((w-1)l/4+o(P)\). For uniformity, ignore all primes below \(P^{1/2}\) at cost \(o(P)\). On the other bands the theorem's error is \(o(l_j)\) uniformly over the four residue classes and endpoints \(l_j\gg P^{1/2}\); sum the geometric series. Since \(C(w-1)(1+\eta)<4\), adjoining a factor 5 still gives a CRT period \(o(Y)\). Each \(p\) has \((p-(-3/p))/3\) omitted residues for \(N\), as in the previous note (the root of \(O(u)=(2u^3+u)/3\) is the same test). Assign one omitted residue at each such \(p\) and the prescribed residue modulo 5. The CRT class meets the target block, and every target in that class in the block fails the selector. The block cutoff \(P\) covered every \(C\log N\).

**A second, weaker statement simultaneously for all powers and mixed products.** For any fixed \(0<c<1\), prescribe an omitted residue at *every* prime \(5<p\le c\log((1+\delta)Y)\), without first filtering by scale. The period is \(O(Y^{c+o(1)})=o(Y)\). Thus infinitely many targets in each residue fail the root congruence \(O(u)\equiv N\bmod T\) for every \(T\) with at least one such prime divisor. In particular this covers the bounded-prime versions of \(T=2^k p^j\) for all \(j\ge1\); the larger constants 267 and 303 are only proved for \(j=1\). Neither statement excludes other scales or a direct seven-term representation.

## Reproducible 1007-digit target at cutoff 250

Take \(Y=92000(585000\cdot2^{1090})^3\), upper endpoint \(\lfloor1001Y/1000\rfloor\), and prime cap 579600, which exceeds \(250\log N\) throughout the block. Put \(N\equiv2\bmod5\) and use the least omitted residue at each of the 192 eligible primes. The smallest lift above the lower endpoint is inside the block and has 1007 digits. Its CRT modulus has 987 digits. The exact example and cutoff check are replayed below; the initial logarithm estimate for locating an exponent is corrected both ways with integer comparisons before deciding eligibility.

```js
const assert=require("node:assert/strict");
const A=88000n,B=92000n,Y=B*(585000n<<1090n)**3n,U=1001n*Y/1000n,cap=579600;
const composite=new Uint8Array(cap+1),primes=[];
for(let p=2;p<=cap;p++)if(!composite[p]){if(p>5)primes.push(p);if(p*p<=cap)for(let q=p*p;q<=cap;q+=p)composite[q]=1;}
const ib=[0,1,3,2,4];
const matches=[];
for(const p of primes){
 const residue=(2*ib[p%5])%5,q=BigInt(p);
 const residueK=[1,2,4,3].indexOf(residue);
 let j=Math.max(residueK,Math.floor((1090+Math.log2(585000/p)-residueK)/4)*4+residueK);
 const big=k=>B*(q<<BigInt(k))**3n;
 while(j>=residueK+4&&big(j-4)>=Y)j-=4;
 while(big(j)<Y)j+=4;
 if(A*(q<<BigInt(j))**3n<=U)matches.push(p);
}
assert.equal(matches.length,192);assert.equal(matches[0],577);assert.equal(matches.at(-1),296929);
let N=2n,M=5n;const tests=[];
for(const p of matches){
 const seen=new Uint8Array(p),q=BigInt(p),inv3=(p%3===1?(2*p+1)/3:(p+1)/3);
 for(let x=0;x<p;x++)seen[((2*((x*x)%p)*x+x)%p*inv3)%p]=1;
 const bad=seen.indexOf(0);assert.ok(bad>=0);tests.push([q,BigInt(bad)]);
 const power=(x,n)=>{let s=1n;while(n){if(n%2n)s=s*x%q;x=x*x%q;n/=2n;}return s;};
 N+=M*(((BigInt(bad)-N%q+q)*power(M%q,q-2n))%q);M*=q;
}
assert.equal(M.toString().length,987);
N+=((Y-N+M-1n)/M)*M;
assert.ok(Y<=N&&N<=U);
assert.equal(N.toString().length,1007);assert.equal(N%5n,2n);
for(const [p,bad] of tests)assert.equal(N%p,bad);
assert.ok((N-Y).toString().startsWith("27322752649500948020"));
assert.ok((N-Y).toString().endsWith("574437611850182"));
// e^(a/b) > c follows from a positive Taylor partial sum.
function expAbove(a,b,c,k=60n){
 let num=1n,den=1n,term=1n;
 for(let j=1n;j<=k;j++){term*=a;num=num*b*j+term;den*=b*j;}
 return num>c*den;
}
assert.ok(expAbove(693148n,1000000n,2n));
assert.ok(expAbove(1328n,100n,585000n));
assert.ok(expAbove(1143n,100n,92000n));
assert.ok(250n*(1000n+11430000n+3n*13280000n+3270n*693148n)<1000000n*BigInt(cap));
for(const [c,a,b] of [[267n,88000n,92000n],[303n,75000n,78000n]])assert.ok((c+4n)**3n*a>c**3n*b);
console.log("Verified the 192-prime, 1007-digit scale selector miss.");
```
