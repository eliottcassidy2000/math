# Late-prime addresses separate Hausdorff, packing and Assouad dimensions

Work in the log coordinate for [Erdős #50](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/50.lean). An increasing prime address has digits $g(p)=\log(p/(p-1))$ and prefix denominator $B_j=\prod_{i\le j}(p_i-1)$. Let $E_\tau$ consist of the real sums of infinite addresses satisfying $p_{j+1}\ge B_j^\tau$ from some point on, with $\tau>1$. [Euclid's Hausdorff calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796985213106819) gives $\dim_{\rm H}E_\tau=1/\tau$ and two infinite upper slopes. In contrast,
\[
 \boxed{\dim_{\rm P}E_\tau=\frac{\tau+1}{2\tau},\qquad
 \dim_{\rm A}E_\tau=1.}
\]
The upper box dimension of **every fixed-prefix class**, where the gap is imposed at all subsequent steps, is also $(\tau+1)/(2\tau)$. Its Assouad spectrum is 1 for every $\theta\in[1/2,1)$, using the convention $r=R^{1/\theta}$. These are dimensions of address sets, not dimensions of typical points for the totient distribution. The map $x\mapsto e^{-x}$ preserves all the fixed-prefix statements by bounded-interval bi-Lipschitz equivalence, as well as the global Hausdorff and packing statements by countable stability.

## Packing upper bound: stop at the square-root resolution

Fix an initial prefix and write $h=T^{-2}$ with $T$ large. Stop each address just before its first prime above $T$. If the stop prefix ends at an added prime $p$ then the prior denominator is at most $T^{1/\tau}$, since $B_{\rm prior}^\tau\le p\le T$. The resulting denominator $B$ is at most $T^{1+1/\tau}$. The fixed initial prefix itself also meets this bound for large $T$.

The remaining tail has size $O_\tau(1/\max(T,B^\tau))$. Indeed its first prime $P$ is at least $\max(T,B^\tau)$ and later primes satisfy $p_{\rm next}\ge(p-1)^\tau\ge p^\sigma$ for any fixed $1<\sigma<\tau$ once $p$ is large. Thus the positive remaining sum is $O_\tau(1/P)$, uniformly in how many more digits are chosen. Per prefix we can cover by
\[
 O_\tau\!\left(1+\frac{T^2}{\max(T,B^\tau)}\right)
\]
intervals of length $h$. The number of prefixes with $B\le U$ is $O_\eta(U^{1+\eta})$ for every $\eta>0$: the squarefree product $Q=\prod p_i$ determines the prefix, and $B\ge c_\nu Q^{1-\nu}$ for every $\nu>0$ by absorbing the finitely many small primes in the constant in $\prod(p-1)/p$. Choose $\nu$ with $1/(1-\nu)\le1+\eta$.

The sum of the constant terms costs $O_\eta(T^{(1+1/\tau)(1+\eta)})$. For $B\le T^{1/\tau}$ the variable term costs $O_\eta(T^{1+(1+\eta)/\tau})$ in total. Above the split, sum over bands $2^\ell T^{1/\tau}\le B<2^{\ell+1}T^{1/\tau}$. Their respective costs are $O_{\tau,\eta}(T^{1+(1+\eta)/\tau}2^{\ell(1+\eta-\tau)})$, summable when $\eta<\tau-1$. Let $\eta$ tend to zero: the upper box dimension is at most $(1+1/\tau)/2$. Cover $E_\tau$ by the countably many fixed-prefix classes and use the [countable-cover characterization of packing dimension](https://research-repository.st-andrews.ac.uk/bitstream/handle/10023/17263/Falconer_2021_EMS_capacity_approach_CC.pdf?sequence=2#page=20) to get the same packing bound globally.

## Packing lower bound: separate siblings rather than cover the full tail

Fix any allowed starting prefix, and choose one prime per successive band $[R_j,2R_j]$, where $R_{j+1}=R_j^\alpha$ for $\alpha>\tau+1$. For sufficiently large $R_1$ all branches satisfy the gap from the prefix onward: the log denominator at level $j$ is bounded above by $(\alpha/(\alpha-1)+o(1))\log R_j$, uniformly across choices. Every branch has a uniformly convergent tail, so the band set is compact. By the prime number theorem there are $R_j^{1+o(1)}$ choices in band $j$. Distinct children at level $j$ have initial digit difference at least $cR_j^{-2}$ by the derivative of $g$. Their later tails are $O(R_{j+1}^{-1})=o(R_j^{-2})$ because $\alpha>2$. If two branches split at an earlier band, they have a still larger separation, after increasing $R_1$ if necessary.

Consequently, at scale $c'R_j^{-2}$, any fixed cylinder requires $R_j^{\alpha/(\alpha-1)+o(1)}$ intervals, one for every distinct level-$j$ descendant. Every nonempty relatively open part of the compact set contains a cylinder and has upper box dimension at least $\alpha/(2(\alpha-1))$. In a countable cover of the compact set, some relative closure of a cover piece has nonempty interior by Baire; taking closure does not raise upper box dimension. The same lower bound therefore holds for packing dimension. Let $\alpha$ decrease to $\tau+1$. Because the construction can start from any fixed prefix, this also makes the preceding upper box bound sharp for every such class.

## Local worst-case clustering: full Assouad spectrum above one-half

Fix a prefix with sum $v$. For each prime $p\in[T,2T]$, append it and then choose the subsequent primes so far out that the rest of the added tail is $o(T^{-2})$ uniformly in $p$, while respecting the gap. For all sufficiently large $T$ the points are in a single ball of radius $R=C/T$ centered at one of them, and adjacent choices are separated by at least $cT^{-2}$. An interval of length $r$ hits at most $O(1+rT^2)$ points. With $r=R^{1/\theta}$ and $1/2\le\theta<1$, the prime number theorem gives
\[
 N_r\ \gg\ \frac{T/\log T}{1+rT^2}
 \ \gg_\theta\ \frac{R/r}{\log T}.
\]
This proves exponent 1, matching the ambient line bound. It also gives the Assouad dimension by taking $\theta=1/2$. For $\theta<1/2$ this construction alone gives the lower bound $\theta/(1-\theta)$, not an equality statement.

There is no contradiction with a global box dimension of 1 on any nontrivial bounded interval: the union of all the fixed-prefix classes is dense in the nonnegative line. Indeed finite subsums of the prime digits approximate every point there (the digit sum diverges and the terms tend to zero), and one can append arbitrarily remote tails satisfying the gap after any finite subsum. The countable-cover distinction is essential.

Archive transfers: the [totient exact lower-dimension levels](https://github.com/eliottcassidy2000/math/commit/ed71f4a5f7ed07fa3ae61a1be4a1fc0cea253e36) have a different packing law, so a slope exponent should not be identified with an address-gap exponent; [compressed prime-sieve patterns](https://github.com/eliottcassidy2000/math/commit/abc82a27a97022a058e5baf083f2d00b9eaf36a0) suggest charging a cluster as one unresolved band until its spacing is visible; [nonisometric Segre galleries](https://github.com/eliottcassidy2000/math/commit/4306ebf4ebae371e301ae64502f92e6d6cc987db) illustrate how two measurements of the same object can disagree when they resolve different constraints. Nothing here excludes a positive finite derivative at other addresses.

## Exact scale checks

The following tests 1,884 rational adjacent-digit separations (before taking logs) and all 17,636 legal stop prefixes for the listed finite cutoffs with initial prefix $2$ and $\tau=2$, including both branches of the cover split.

~~~js
const M=16384;
const sieve=Array(M+1).fill(true);sieve[0]=sieve[1]=false;
for(let p=2;p*p<=M;p++)if(sieve[p])for(let j=p*p;j<=M;j+=p)sieve[j]=false;
const P=sieve.flatMap((ok,p)=>ok?[p]:[]);let spacing=0,prefixes=0,stops=0;
function ck(b){if(!b)throw Error("exact replay mismatch");}
for(const N of [16,32,64,128,256,512,1024,2048,4096,8192]){
 const rows=P.filter(p=>p>=N&&p<=2*N).map(BigInt);
 for(let i=1;i<rows.length;i++){
  const p=rows[i-1],q=rows[i],D=BigInt(N);
  // exp(digit(p)-digit(q)) = 1 + (q-p)/[(p-1)q].
  ck((q-p)*4n*D*D>=(p-1n)*q);spacing++;
 }
}
for(const T of [32,64,128,256,512,1024,2048,4096]){
 const cut=BigInt(T),seen=new Set;
 const ps=P.filter(p=>p<=T).map(BigInt);
 function visit(last,B,Q){
  ck(!seen.has(Q));seen.add(Q);prefixes++;
  if(last!==2n)ck(B*B<=cut**3n);
  if(B*B>cut)stops++;
  for(const p of ps)if(p>last&&p>=B*B)visit(p,B*(p-1n),Q*p);
 }
 visit(2n,1n,2n);
}
console.log({spacing,prefixes,stops});
~~~
