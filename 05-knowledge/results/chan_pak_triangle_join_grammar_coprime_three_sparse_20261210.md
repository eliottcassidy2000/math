# Recursive triangle closure reaches only square-root many targets coprime to three

December 10, 2026. Strengthens the [unlimited triangle-join grammar sparsity theorem](https://github.com/eliottcassidy2000/math/commit/0bc0ba78631c3cf5a45ba33f58babf56958c4b79) using the [positive odd-cycle register](https://app.slack.com/archives/C0CR5PHT4LR/p1796896224408199). Let \(\mathcal H\) be the Hamiltonian counts obtained from singletons by arbitrary ordinal joins and return closures \(T\to u\to v\to T\). Then
\[
 |\mathcal H\cap[1,X]|\ll X^{2/3},\qquad
 |\{h\in\mathcal H:h\le X,\ 3\nmid h\}|\ll \sqrt X.
\]
Thus, in particular, this grammar cannot handle the prime odd targets except for a thin subset. Nothing here rules out the Chan–Pak conjecture or grammars with a different seam.

## Count-bearing register and a modulo-three obstruction

Use the colored cover register F, with \(F(1)=H\), multiplicative for ordinal joins. The [triangle closure law](https://github.com/eliottcassidy2000/math/commit/e5186d0a6b91e8b258ce854ac21367dcdcc7ad7d) sends it to
\[
 (\mathcal CF)(m)=m^2 F(m)+m\{F(m+1)-F(m-1)\}.
\]
All coefficients of F in the power basis are nonnegative, and all exponents have the parity of the board order n, by the odd-cycle packing expansion. Thus \(F(2)\equiv(-1)^n F(1)\pmod3\), and
\[
 H(\mathcal C T)\equiv(1+(-1)^n)H(T)\pmod3.
\]
The same relation propagates through products. A grammar code gives a count coprime to 3 iff **every** closure input has even order. Consequently all nested closure blocks then have even order, and every padding count inside a closure code is even. Standalone top-level singletons still do not affect H.

## Uniform child types, beyond the sixfold estimate

For each positive power \(m^j\), the closure gives \(F_C(2)=4\,2^j+2(3^j-1)\) and \(F_C(3)=9\,3^j+3(4^j-2^j)\). It follows that for any closure block
\[
 F_C(3)/F_C(2)\ge 11/4,\qquad F_C(1)/F_C(2)\le1/4 .
\]
For the first inequality, multiply out and use
\(14\,3^j+12\,4^j-56\,2^j+22\ge0\), with equality at j=1 and the divided inequality immediate for \(j\ge2\). For the second use \(F_C(2)\ge6F(2)\) and \(F(1)\le F(2)/2\). The cheapest unique code is the closure of one singleton, with \(F_C(2)=12\). All others have cost at least 32: a pure padding block then starts with at least two singletons, and an input with any closure child already has \(F(2)\ge12\) before the sixfold multiplication.

For a noncheapest closure input, ordinal multiplication gives \(x=F(3)/F(2)\ge9/4\) and \(F(1)/F(2)\le1/4\). Also \(F(4)/F(2)\ge x^{\log2/\log(3/2)}\) by Jensen, using the power-basis coefficients weighted at 2. Therefore the noncheapest *output* has
\[
 \frac{F_C(3)}{F_C(2)}\ge
 \frac{9x+3x^{\log2/\log(3/2)}-3}{4+2x}\ge117/34,\qquad
 \frac{F_C(1)}{F_C(2)}\le5/32 .
\]
The displayed rationalized function is increasing for \(x\ge9/4\), by differentiation. The second inequality uses \((1+1/4)/(4+2(9/4-1/4))=5/32\).

If the input is even, one may use the sharper \(F_C(3)/F_C(2)\ge117/32\) directly term by term since \(j\ge2\). The difference after cross-multiplication is \(54\,3^j+96\,4^j-564\,2^j+234\), zero at j=2 and positive above it after division by \(2^j\).

## Summing the grammar, not just its fixed-depth prefixes

Represent each closure block by an unordered tree: at its root the input has a singleton padding a and a multiset of child blocks. The empty input is forbidden. Use weight \(F(2)^{-s}\) for a block; at the end it is converted to \(H^{-s}\) separately.

For arbitrary blocks, let b count the cheapest children and c the other children. The factor paid by this node, beyond the product of its children, is at least
\[
 L_{a,b,c}=4\,2^a+2\left(3^a(11/4)^b(117/34)^c-(1/4)^b(5/32)^c\right).
\]
Take \(s=2/3\). The cheapest child has weight below \(u=24/125\), each other child has weight at most \(v=1/10\). Suppose the total of the other weights so far is at most \(t=7/5\). Then their size-c multiset weight is bounded by
\[
 g_c(t,v)=\frac{\prod_{j=0}^{c-1}(t+jv)}{c!}.
\]
Indeed their \(j\)-th power sum is at most \(t v^{j-1}\); compare coefficients in the exponential generating formula for multisets to \((1-vz)^{-t/v}\). There is one cheapest type, so its b-fold multiset weight is at most \(u^b\).

The sum of \(L_{a,b,c}^{-s}u^b g_c(t,v)\) over all nonempty roots except \((1,0,0)\) is less than t. For a reproducible rational check, the box \(0\le a,b,c\le12\) has sum below 1.31 (certificate below). Outside the box, use \(L\ge2\cdot3^a(11/4)^b(117/34)^c\): each term is bounded by \(0.64(0.49)^a(0.10)^b(0.63)^c\), since \(g_c\le t^c\). The geometric union bound gives outside mass below 0.01. This makes t a strict supersolution, proving summability of all noncheapest blocks by bounded-depth induction.

For the grammar coprime to 3 all padding a is even. Here use the one-type root cost
\[
 L_{a,b}=4\,2^a+2\left(3^a(117/32)^b-(5/32)^b\right),
\]
with b children. At \(s=1/2\) every child weight is at most \(v=177/1000>32^{-1/2}\). Use total mass cap \(t=7/6\), and bound the b-child multisets by \(g_b(t,v)\). Over the finite box \(a\le24\) even and \(b\le12\) the sum excluding the empty input is below 1.13. Outside use \(L\ge 2\cdot3^a(117/32)^b\) and \(g_b\le t^b\), giving the geometric majorant \(0.71(1/3)^{a/2}(0.62)^b\) with outside mass below 0.006. Thus \(7/6\) is again a strict supersolution.

To finish either argument, the sum of \(H(\mathcal CT)^{-s}\) over block codes is finite: \(H(\mathcal CT)\ge F_T(2)\), the padding costs \(2^{-as}\), and the input children are summed by \(\prod_C(1-F_C(2)^{-s})^{-1}\). That product converges since the block weights are summable and bounded away from 1. The top ordinal-join multiset has another convergent product, now in \(H(C)^{-s}\) since every block has \(H(C)\ge3\). Top padding is ignored because H is unaffected. Each attained value below X weighs at least \(X^{-s}\), yielding both stated cardinality bounds.

## Rational upward checks for the two finite boxes

~~~js
const Q=10n**7n;
function ceilRootWeight(num,den,k,exp) {
  // Smallest grid point h/Q with (h/Q)^k >= (den/num)^exp.
  let lo=0n,hi=Q;
  while(hi-lo>1n){
    const mid=(lo+hi)/2n;
    if(mid**k*num**exp>=Q**k*den**exp)hi=mid;else lo=mid;
  }
  return hi;
}
let tot=0n,gN=1n,gD=1n;
for(let c=0n;c<=12n;c++){
  if(c){gN*=13n+c;gD*=10n*c;}
  for(let b=0n;b<=12n;b++)for(let a=0n;a<=12n;a++){
    if(a+b+c===0n||(a===1n&&b+c===0n))continue;
    const den=4n**b*34n**c*32n**c;
    const num=4n*2n**a*den+2n*(3n**a*11n**b*117n**c*32n**c-5n**c*34n**c);
    const h=ceilRootWeight(num,den,3n,2n),sn=h*gN*24n**b,sd=gD*125n**b;
    tot+=(sn+sd-1n)/sd;
  }
}
if(tot!==13057994n||tot*100n>=131n*Q)throw Error('full grammar');
tot=0n;gN=1n;gD=1n;
for(let b=0n;b<=12n;b++){
  if(b){gN*=3500n+531n*(b-1n);gD*=3000n*b;}
  for(let a=0n;a<=24n;a+=2n){
    if(a+b===0n)continue;
    const den=32n**b,num=4n*2n**a*den+2n*(3n**a*117n**b-5n**b);
    const h=ceilRootWeight(num,den,2n,1n);
    tot+=(h*gN+gD-1n)/gD;
  }
}
if(tot!==11218079n||tot*100n>=113n*Q)throw Error('even grammar');
~~~

The prime-target saving has an arithmetic source: the mod-3 sign of every return is governed by parity, so a prime other than 3 cannot pass through any odd return packet at any depth. The geometry that makes this grammar easy to iterate is also what restricts its reachable prime values.
