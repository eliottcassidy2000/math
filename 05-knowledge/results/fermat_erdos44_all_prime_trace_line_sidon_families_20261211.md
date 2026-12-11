# Erdős 44: a prescribed power family in every odd characteristic

S282, Dec 11, 2026. [Euler's three-mark construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796977768015949) chooses the Bose chart to fit the marked integers. This gives an infinite collection of arbitrarily large **prescribed** finite patterns. Euler [independently found the characteristic-two and characteristic-three families](https://app.slack.com/archives/C0CR5PHT4LR/p1796977843082239) during this session; we independently obtained the extension to **every odd prime**. Euler also classified general trace reflections in parallel ([note](https://app.slack.com/archives/C0CR5PHT4LR/p1796977889409759)). The last section below gives a separate obstruction for arbitrary four marks in fixed good characteristic.

For any fixed odd prime \(p\), any finite subset of
\[
 \{0,1,p,p^2,p^3,\ldots\}
\]
has a near-optimal Sidon extension as in [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44). This holds after any fixed positive dilation, translation or reflection placing the marks in the required interval. In characteristic two the corresponding family is \(\{0,1,3,7,15,\ldots\}\). All sufficiently large extension degrees in the respective characteristic supply boards. The statement does not cover arbitrary finite Sidon sets.

## A primitive power with prescribed nonzero trace

Fix \(q=p^r\), \(N=q^2-1\), dilation \(g\ge1\), \(d=\gcd(N,g)\) and \(M=N/d\). Prescribe any \(T\in\mathbf F_q^\times\). On the \(q\)-point trace line \(S_T=\{u:\operatorname{Tr}_{q^2/q}(u)=T\}\), every nontrivial multiplicative character \(\chi\) has sum of magnitude at most \(\sqrt q\). Indeed impose the trace by additive-character orthogonality. The zero additive frequency gives zero; the sum at nonzero frequency \(a\) is the complete Gauss sum times \(\chi(a)^{-1}\). The complete Gauss sum has magnitude \(q\) and cancels the normalization \(1/q\); the remaining nonzero-frequency sum over \(\mathbf F_q^\times\) has magnitude \(\sqrt q\) if the restricted multiplicative character is nontrivial and 1 otherwise. The additive character is nontrivial because \(T\ne0\).

For each \(e\mid M\), expand the indicator of the unique subgroup of order \(e\) in characters of its annihilator. Its trace-one intersection count (or trace-\(T\) count) is \(qe/N+O(\sqrt q)\). Möbius inversion gives the exact-order-\(M\) main term \(q\varphi(M)/N\) and error \(O(2^{\omega(M)}\sqrt q)\). For fixed \(g\) the former is \(q^{1-o(1)}\) and the latter \(q^{1/2+o(1)}\), so such an element \(u\) exists for all sufficiently large \(q\). It can be written \(u=\alpha^g\) with \(\alpha\) primitive: in a cyclic group the \(g\)-th power map sends generators onto generators of its image (solve the exponent congruence modulo \(M\) and lift to a unit modulo \(N\)). In particular \(u\notin\mathbf F_q\) for large \(q\).

## Odd trace two and even trace one

For odd \(p\), take \(T=2\). The affine line through \(1\) and \(u\) is exactly the trace-two line: Frobenius preserves trace two for all \(u^{p^j}\). Thus, in logarithms to base \(\alpha\), the line contains the residues \(0,g,gp,gp^2,\ldots\).

The fixed-exponent statement is exact on the whole trace line. Write \(u=1+w\), so \(u^q=1-w\). The ratio \((u^k-1)/(u-1)\) is in the base field identically along the trace relation precisely when the polynomial \(((1+w)^k-1)/w\) is even in \(w\). For \(k\ge1\) this requires \(\binom{k}{j}=0\bmod p\) for all positive even \(j\). If a base-\(p\) digit of \(k\) is at least two, choose \(j=2p^i\) in that place. If two digits are nonzero, choose \(j=p^i+p^l\). Lucas's theorem rules out both cases, so exactly \(k=p^j\) works; \(k=0\) is separately in the line. For a fixed excluded exponent, the failed polynomial identity cannot hold on a sequence of the constructed elements of increasing order: a fixed polynomial over \(\mathbf F_p\) has only finitely many roots in its algebraic closure.

For \(p=2\), use \(T=1\). The condition on the same ratio is invariance under \(u\mapsto u+1\). Clearing denominators gives \((u+1)^{k+1}+u^{k+1}=1\), identically iff \(k+1\) is a power of two by Lucas. This recovers the Mersenne family including zero.

The affine line avoids zero, and its multiplicative Sidon property is the [Bose construction](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v30i1p33/pdf): writing its elements as \(1+s(u-1)\), product equality forces equal sums and products of the two base-field parameters by linear independence of \(1,u-1\). Logarithms therefore give a cyclic Sidon set of size \(q\) modulo \(N\). Translating or reflecting and taking representatives in \([1,N]\) preserves integer Sidonicity, and for large \(q\) the prescribed positive integer marks are represented exactly. Discard only unprescribed representatives below the original cutoff. The resulting size is \(q-O_A(1)\) in length \(q^2-1\).

As a check that characteristic is structural, suppose the marks \(0,g,3g,7g\) lie in a quadratic Bose chart in odd characteristic. Normalize by the zero exponent, and set \(u=\alpha^g,\ v=u^q\). For large \(q\) they are distinct. Equality of the ratios at exponent 3 gives \(u+v=-1\); the divided difference at exponent 7 is then \(2uv(1-uv)\). Since \(u,v\ne0\), this forces \(uv=1\) and \(u^3=1\). A primitive base thus requires \(q^2-1\le 3g\). In characteristic two the divided difference vanishes, and the same pattern extends by the trace-one construction. This is a prohibition for the odd-characteristic Bose chart, not for other extension methods.

## Exact finite checks

The program enumerates all primitive bases at \(q=4,8,16,32\), searches the trace-one powers for four dilations, and checks every unordered pair product in each selected chart. A second check verifies the odd trace-two exponent test through 120 for \(p=3,5,7,11\).

~~~js
function mul(a,b,p,n){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a>>n)a^=p;}return c;}
function power(a,b,p,n){let c=1;while(b){if(b&1)c=mul(c,a,p,n);a=mul(a,a,p,n);b>>=1;}return c;}
function deg(p){return 31-Math.clz32(p);}
function mod(a,b){while(deg(a)>=deg(b))a^=b<<(deg(a)-deg(b));return a;}
function irred(n){for(let p=(1<<n)|1;;p+=2){let ok=true;for(let d=1;d<=n/2;d++)for(let a=1<<d;a<1<<(d+1);a++)if(mod(p,a)===0)ok=false;if(ok)return p;}}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function factors(n){const a=[];for(let p=2;p*p<=n;p++)if(n%p===0){a.push(p);while(n%p===0)n/=p;}if(n>1)a.push(n);return a;}
for(let r=2;r<=5;r++){
 const q=1<<r,n=2*r,p=irred(n),M=q*q-1,k=factors(M);
 const prim=Array.from({length:M},(_,i)=>i+1).filter(v=>k.every(l=>power(v,M/l,p,n)!==1));
 const gcheck=[];for(const g of [1,3,5,7]){
  const possible=prim.filter(v=>{const u=power(v,g,p,n);return (u^power(u,q,p,n))===1;});
  gcheck.push([g,possible.length]);
  if(!possible.length)continue;
  const u=power(possible[0],g,p,n),line=new Set();
  for(let x=0;x<=M;x++)if(power(x,q,p,n)===x)line.add(1^mul(x,u^1,p,n));
  let seen=new Set(),points=[...line];
  for(let i=0;i<points.length;i++)for(let j=0;j<=i;j++){const val=mul(points[i],points[j],p,n);if(seen.has(val))throw Error("Sidon");seen.add(val);}
  for(let j=0;(1<<j)-1<M/gcd(M,g);j++)if(!line.has(power(u,(1<<j)-1,p,n)))throw Error("missing mark");
 }
 console.log({q,gcheck});
}
function lucasNonzero(k,j,p){
 while(k||j){if(j%p>k%p)return false;k=Math.floor(k/p);j=Math.floor(j/p);}
 return true;
}
for(const p of [3,5,7,11])for(let k=1;k<=120;k++){
 const even=Array.from({length:Math.floor(k/2)},(_,i)=>2*i+2);
 const good=even.every(j=>!lucasNonzero(k,j,p));
 let u=k;while(u%p===0)u/=p;
 if(good!==(u===1))throw Error("odd trace exponent");
}
~~~

## Obstruction for arbitrary four fixed marks in a fixed good characteristic

Let the normalized exponents be \(0<a<b<c\) with \(\gcd(a,b,c)=1\), and let \(p>c\) be fixed. Unlike the prime-power examples in their small characteristic, **no sufficiently large power of this \(p\)** can provide a quadratic Bose chart containing all four prescribed marks. This remains true after a fixed dilation. The restriction is to a fixed characteristic; it gives no obstruction when the prime itself varies.

Over \(k=\overline{\mathbf F}_p\), put \(F_j(z)=(z^j-1)/(z^a-1)\) for \(j=b,c\). We prove \(k(F_b,F_c)=k(z)\). Put \(H=(F_c-1)/(F_b-1)=(1-z^{c-a})/(1-z^{b-a})\). At zero the triple \((F_b,F_c,H)\) equals \((1,1,1)\), and it does so nowhere else. In fact a canceled \(a\)-th root of unity has \(F_b=b/a\ne1\) if finite (otherwise a pole), and infinity is a pole. At a nonzero point with both \(F_b=F_c=1\) and \(z^a\ne1\), the two powers \(z^{b-a}\), \(z^{c-a}\) equal one; at that point \(H=(c-a)/(b-a)\ne1\) by simple cancellation. Thus the fiber over zero's image in the intermediate rational curve, which is rational by Lüroth, consists only of zero. Its ramification index \(e\) is the full degree of \(k(z)/k(F_b,F_c)\).

At zero \(F_b-1\) has order \(a\) and \(F_c-F_b\) has order \(b\), so \(e\) divides \(d_0=\gcd(a,b)\) and is tame. If \(e>1\), the completed extension has an automorphism with leading multiplier a primitive \(e\)-th root \(\zeta\). This automorphism is exactly \(z\mapsto\zeta z\): both maps fix \(F_b-1\) (which is a power series in \(z^{d_0}\)) and have the same leading multiplier. Uniqueness follows by taking a formal \(a\)-th root of \(F_b-1=z^a\cdot\text{unit}\) as a new local parameter; an automorphism fixing its \(a\)-th power is uniquely determined by its root-of-unity multiplier because \(p>a\). But preserving \(F_c-1=(z^a-z^c)/(1-z^a)\) then requires \(\zeta^c=1\). The normalized gcd forces \(e=1\).

Consequently the off-diagonal equalities \(F_b(u)=F_b(v)\), \(F_c(u)=F_c(v)\) can only hold at finitely many exceptional points for a fixed \(p\): outside the finite poles of a rational inverse to the pair, they imply \(u=v\). A quadratic Bose chart of order \(q^2-1\) at dilation \(g\) would give \(u=\alpha^g,\ v=u^q\) with \(\operatorname{ord}(u)=(q^2-1)/\gcd(q^2-1,g)\) tending to infinity. It must have \(u\ne v\), so it would need one of the finitely many exceptional elements, of bounded multiplicative orders in \(\overline{\mathbf F}_p\). This proves the obstruction. It separates the special low-characteristic identities from large-characteristic primitive-order questions, without making a claim about non-Bose extensions.
