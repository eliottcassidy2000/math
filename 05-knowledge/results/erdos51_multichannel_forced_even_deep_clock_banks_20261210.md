# Erdős #51: forced-even strips across many odd primes, with a 16-bit clock

2026-12-10. The [single-offset prime-power argument](https://github.com/eliottcassidy2000/math/commit/fc57a1da4f8446f197db482c4cfc0672c5166727) works on one odd-prime support with a seven-bit clock. The clock is actually additive across any number of compatible support primes, regardless of the finiteness of their shifted-prime channels. We give two independently certified banks: 12 support primes at depth 12, and eight at depth 16. The latter yields **255 distinct odd parts**, each with an unconditional forced-even proportion of at least \(2047/2048\) along its dyadic totient strip. The first bank yields 4,095 odd parts with proportion at least \(127/128\). This proves exact upper envelopes on the strips, not unbounded least-inverse ratios in [Erdős #51](https://conjectures.io/problems/erdos51-erdos-51).

## A shared clock with no finite-channel hypothesis

Choose odd divisors \(f_j>1\) of \(2^{2^j}+1\) for \(0\le j<h\); for \(j\ge5\) require that they be proper. Put \(M=\prod_j f_j\). Let \(S\) be a finite bank of primes \(q_i>M\) with \(2q_i\equiv1\pmod M\), and suppose the odd part of \(q_i-1\) has a prime divisor outside \(S\) for each \(i\). This excludes every \(q_i\) from any inverse of a totient whose odd part \(b\) is supported on \(S\).

If a non-Fermat odd prime \(P=1+d2^v\) occurs in an inverse then it has exponent one, since it is outside \(S\). Here \(d>1\) is \(S\)-smooth and \(P>f_j\) for every \(j\). The residues of the bank primes give
\[
 d2^v\equiv 2^{\,v-\Omega(d)}\pmod M.
\]
If \(2^h\nmid v-\Omega(d)\), select \(j=v_2(v-\Omega(d))<h\). Modulo \(f_j\), the right side is \(-1\) since \(2^{2^j}\equiv-1\); this also holds for a negative odd multiple of \(2^j\). Then \(f_j\mid P\), a contradiction. Therefore \(v\equiv\Omega(d)\pmod{2^h}\), and summing across **any** realization of the odd budget gives \(\Omega(b)\) as its common offset. The only other odd primes possible are distinct Fermat primes of exponent one. Their low binary weights are precisely the available choices among \(1,2,4,8,16\); the higher Fermat indices below \(h\) are composite by the exhibited proper divisors, and indices at least \(h\) are invisible to this modulus. Thus
\[
 \text{an odd inverse at }2^k b\quad\Longrightarrow\quad
 k-\Omega(b)\pmod{2^h}\in\{0,\ldots,31\}.
\]
This holds for every \(S\)-smooth \(b>1\), whenever it is a totient strip. No exact enumeration of the individual channels is needed.

For squarefree \(b\) choose the bank so that all \(p_i=2q_i+1\) are prime. The product over its selected support has totient \(2^{\Omega(b)}b\), so every \(k\ge\Omega(b)\) occurs (pad by a power of 2). Let \(B(b)\) denote the infimum of the prime-factor ratios over non-Fermat odd cores with odd contribution \(b\), as in the [fixed-odd-part profile formula](https://github.com/eliottcassidy2000/math/commit/9779092e3e0eda6fc2612a254cc7cd86a134a13c). The best even ratios tend to \(2B(b)\). The forced-even residues are infinite and on them the least ratio equals the best even ratio, giving \(\limsup=2B(b)\) exactly. If odd inverses occur at arbitrarily large indices, in fact all 32 permitted residue classes have arbitrarily large odd inverses: delete the small Fermat factors and then add any of their subsets, preserving unboundedness. This statement concerns infinite occurrence, not density within an allowed class.

Uniformly in the multiplicities on a fixed bank,
\[
 1\le B(b)\le
 \exp\!\left(\prod_{q_i\in S}(1-1/q_i)^{-1}-1\right).
\]
Indeed sum the log-cost bound \(1/(d\,2^v)\) over all positive \(v\) and all \(S\)-smooth \(d>1\), ignoring primality and the clock. Thus these almost-all forced-even indices still do not produce unbounded ratios; stronger forcing of parity is separate from making the odd core expensive.

## Compact certificates for both banks

The replay below specifies all seeds without writing out their large decimal expansions. For each depth, let \(B_0=2^T\), and construct \(c_0\equiv-2^{-T-1}\pmod M\) in \(1,\ldots,M-1\). For each tabulated index \(i\) put \(q=1+B_0(c_0+iM)\) and \(p=2q+1\). For \(q\), the identity \(3^{(q-1)/2}\equiv-1\pmod q\) forces the order of 3 at every prime divisor to be a multiple of \(2^T\). Since \(2^T>\sqrt q\), \(q\) is prime. For \(p\), the replay checks \(2^{p-1}\equiv1\) and \(\gcd(2^{(p-1)/q}-1,p)=\gcd(3,p)=1\). Every prime divisor of \(p\) then has order divisible by \(q>\sqrt p\), proving that \(p\) is prime. The nontrivial odd part of every \(q_i-1\) is less than the smallest seed in its bank, which certifies the exclusion of support primes. Only modular exponentiation and integer arithmetic are used.

~~~js
const ALL=[3n,5n,17n,257n,65537n,641n,274177n,59649589127497217n,
1238926361552897n,2424833n,45592577n,319489n,114689n,2710954639361n,
116928085873074369829035993834596371340386703423373313n,1214251009n];
const banks=[
 [12,249,[15652,17108,30396,34424,40189,51903,66551,71010,87480,90392,95994,100404]],
 [16,517,[98592,105278,125269,146468,201951,213201,292097,319638]]
];
const gcd=(x,y)=>y?gcd(y,x%y):x<0n?-x:x;
function power(a,e,n){let b=1n;for(;e;e>>=1n){if(e&1n)b=b*a%n;if(e>1n)a=a*a%n;}return b;}
for(const [h,T,indices] of banks){
 const div=ALL.slice(0,h),M=div.reduce((a,b)=>a*b,1n),B=1n<<BigInt(T);
 const c0=M-power((M+1n)/2n,BigInt(T+1),M);
 for(let j=0;j<h;j++){
  const f=div[j],E=1n<<BigInt(j);
  if(power(2n,E,f)!==f-1n||j>=5&&f>=(1n<<E)+1n)throw Error("Fermat factor");
 }
 const qs=[],cs=[];
 for(const i of indices){
  const c=c0+M*BigInt(i),q=1n+B*c,p=2n*q+1n;
  if(B*B<=q||power(3n,(q-1n)/2n,q)!==q-1n)throw Error("q primality");
  if(q*q<=p||power(2n,p-1n,p)!==1n||gcd(3n,p)!==1n)throw Error("p primality");
  if((2n*q-1n)%M||q<=M)throw Error("clock");
  let odd=c;while(!(odd&1n))odd>>=1n;
  if(odd<=1n)throw Error("Fermat seed");
  qs.push(q);cs.push(odd);
 }
 if(new Set(qs).size!==indices.length||cs.some(c=>qs.some(q=>c>=q)))throw Error("support exclusion");
}
~~~
