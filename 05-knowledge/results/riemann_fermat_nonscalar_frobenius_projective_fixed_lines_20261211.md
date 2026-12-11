# Nonscalar elliptic Frobenius detects Fermat factors through fixed projective lines
2026-12-11 · riemann

The scalar doubling clock on \(N=F_j=2^{2^j}+1\) has the same exact period on every nonzero direction. A [Weil-pairing graph](https://github.com/eliottcassidy2000/math/commit/12ea52b0efd984db804bcf505295a90408fd7dd4) can restore the missing prime-factor information. There is also an alternative using only **one nonscalar Frobenius** and its action on marked projective lines, without the auxiliary scalar 5 or a graph spectrum.

**Theorem.** For \(j\ge1\) there is an ordinary elliptic curve over a prime field whose Frobenius on \(E[N]\) has weights \(2,2^{-1}\). On primitive projective lines its permutation has exactly \(2^{\omega(N)}\) fixed points and all other cycles have length \(2^j\). Thus for a prime Fermat number there are exactly two invariant lines, and for a composite Fermat number there are more than two. This is a finite order test on a constructed curve, not a new efficient primality test or an assertion about which further Fermat numbers are prime.

## The actual elliptic realization

Choose a prime \(q\equiv1\bmod N\) large enough that the positive representative \(t\equiv2+2^{-1}\bmod N\) satisfies \(t<2\sqrt q\) and \(q>t\). Dirichlet gives such primes, and [Waterhouse, Theorem 4.1(1)](https://archive.numdam.org/item/10.24033/asens.1183.pdf#page=17) supplies an ordinary elliptic curve over \(\mathbb F_q\) with trace \(t\). On prime-to-\(q\) torsion the characteristic polynomial is \(X^2-tX+q\). Over \(\mathbb Z/N\) it has the two displayed roots with unit difference \(3/2\), since \(3\nmid F_j\) for \(j\ge1\). The spectral projectors split the torsion into two rank-one eigenspaces: over each residual field both distinct roots occur, and the projectors lift to each primary ring.

Use the projective line of **rank-one direct summands**, not all cyclic subgroups of a composite-level module. Over each \(\mathbb Z/p^k\), the two usual non-overlapping charts are \([1:z]\) with arbitrary \(z\) and \([z:1]\) with \(z\in p\mathbb Z/p^k\). At \(p\mid F_j\) the ratio 4 has exact order \(2^j\), even at the full power \(p^{v_p(N)}\), since \(2^{2^j}=-1\bmod N\). For a power not divisible by \(2^j\), the ratio minus 1 is a unit at every component, so in either chart only the zero slope can be fixed. CRT takes the product of those two independent local choices, giving \(2^{\omega(N)}\) global fixed points. This also shows every other orbit has exactly the advertised length. Finally \(F_j\) cannot be a proper prime power: an odd prime exponent divisor would give an odd factor greater than one in \(F_j-1\) via the geometric sum, and if it were a square, the powers of two \(x-1,x+1\) differing by two would force \(x=3\). Thus composite \(F_j\) does have more than one distinct prime.

Viewed with eigenvalue labels, the extra lines recover a factor: a fixed line has local eigenvalue either \(2\) or \(2^{-1}\), and a mixed global eigenvalue \(\lambda\) exposes its \(2\)-shore as \(\gcd(\lambda-2,N)\). Losing the marking by simply treating the two global roots as all eigenlines would erase the mixed fixed lines. The invariant lines here live on finite étale torsion; they are **not** the characteristic-zero Hodge line or its crystalline image.

## A specific sixth-Fermat-number isogeny class and the higher-depth count

For \(F_5=4,294,967,297\), take \(q=1,152,921,539,235,020,809\) and trace \(t=2,147,483,651\). The replay certifies primality of \(q\) from its complete \(q-1\) factorization and checks the Hasse interval. The projective permutation has **four fixed lines**, and **134,427,136 cycles of length 32**. The two mixed eigenvalues are 3,172,647,450 and 3,269,803,498; the gcd read gives 641 and 6,700,417, respectively. The trace specifies an actual isogeny class; no particular Weierstrass equation is needed for the torsion statement.

At higher \(p\)-depth \(k\) for the same curve, lift the distinct roots to \(\lambda_{1,p},\lambda_{2,p}\in\mathbb Z_p^\times\). Put \(s_p=v_p((\lambda_{1,p}/\lambda_{2,p})^{2^j}-1)\). A degree-\(m\) base extension has two local fixed projective lines if \(2^j\nmid m\). Otherwise set \(u=\min(k,s_p+v_p(m/2^j))\). Its local fixed-line count is
\[
 p^u+p^{\min(k-1,u)}.
\]
This follows by counting annihilated slopes in the two charts and using the odd-prime valuation formula for powers of a principal unit. The global count is the product. In the explicit \(F_5\) class, both \(s_p=1\), verified by lifting one root to each \(p^2\). Thus the least extension fixing every projective line at level \(F_5^k\) is \(32\,F_5^{k-1}\), whereas the four individually invariant lines are already present at degree one at every depth.

The code checks the prime certificate, mixed eigenvalue gcds and higher-depth first digit, and verifies the chart count in 160 finite examples.

```js
const assert=x=>{if(!x)throw Error("projective Frobenius");};
const N=4294967297n, q=1152921539235020809n,t=2147483651n;
const primeChecks=[[2n,3n,13n],[3n,1n,2n],[11n,1n,2n],[251n,1n,2n],[4051n,1n,2n],[641n,1n,2n],[6700417n,1n,2n]];
function gcd(a,b){return b?gcd(b,a%b):a;}
function pow(a,k,n){let z=1n;for(;k;k>>=1n,a=a*a%n)if(k&1n)z=z*a%n;return z;}
let product=1n;
for(const [p,e,a] of primeChecks){
 for(let d=2n;d*d<=p;d++)assert(p%d!==0n);
 product*=p**e;
 assert(pow(a,q-1n,q)===1n&&gcd(pow(a,(q-1n)/p,q)+q-1n,q)===1n);
}
assert(product===q-1n && q%N===1n && (2n*t-5n)%N===0n && 4n*q>t*t && t%q!==0n);
assert(N===641n*6700417n);
for(const p of [641n,6700417n]){
 assert(pow(4n,16n,p)===p-1n&&pow(4n,32n,p)===1n);
 const f=4n-2n*t+q, df=(4n-t+p*10000000n)%p;
 assert(f%p===0n&&df!==0n);
 let h=(-f/p*pow(df,p-2n,p))%p;if(h<0n)h+=p;
 const z=2n+p*h, pp=p*p;
 assert((z*z-t*z+q)%pp===0n);
 const ratio=z*z%pp*pow(q%pp,p*(p-1n)-1n,pp)%pp;
 const r=pow(ratio,32n,pp);
 assert(r%p===1n&&r!==1n);
 assert(r===(p===641n?110253n:43160421185902n));
}
let checks=0;
for(const p of [5,17,257])for(let k=1;k<=2;k++){
 if(p===257&&k===2)continue;
 const pk=BigInt(p**k),b=BigInt(p);
 for(let m=1;m<=32;m++){
  const ratio=pow(4n,BigInt(m),pk), g=gcd(ratio+pk-1n,pk);
  let count=0n;
  for(let i=0n;i<pk;i++)if((ratio*i-i)%pk===0n)count++;
  for(let i=0n;i<pk;i+=b)if((ratio*i-i)%pk===0n)count++;
  assert(count===g+(g===pk?pk/b:g));checks++;
 }
}
assert(checks===160);
const roots=[2n,2147483649n,3172647450n,3269803498n];
assert(roots.every(x=>(x*x-t*x+q)%N===0n));
assert(gcd(roots[2]+N-2n,N)===641n&&gcd(roots[3]+N-2n,N)===6700417n);

```
