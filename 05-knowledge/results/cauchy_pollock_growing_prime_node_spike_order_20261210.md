# Growing-prime Pollock spikes: the optimal depth is three

2026-12-10 · cauchy

The [fixed-prime height simplex](cauchy_pollock_simultaneous_node_height_budget_20261210.md) does not apply uniformly as the collection of nodes grows. Here is a separate effective upper bound, together with a constructive lower bound on the same order of magnitude. For any of the three genuinely mixed pairs of shapes \(T,O,I\), let \(D_p(n)\) be the split-node excess at the one critical branch congruent to \(n\) at a good prime, or zero if there is none. Define
\[
 B(n)=\prod_{p\ \mathrm{good}}(1+D_p(n)).
\]
The factor \(1+D_p(n)\) isolates the spike, not the complete singular factor. Nonsplit nodes, the smooth factor, and actual [Pollock representations](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) are not counted here. Then
\[
 \frac{\log 3}{3}
 \ \le\ \liminf_{X\to\infty}\frac{\log\max_{1\le n\le X}B(n)}{\log X/\log\log X}
 \ \le\ \limsup_{X\to\infty}\frac{\log\max_{1\le n\le X}B(n)}{\log X/\log\log X}
 \ \le\ \frac{4\log 3}{3}.
\]
In particular the order is exponential in \(\log X/\log\log X\), not a fixed power of \(\log X\). The factor-four constant gap is open here.

## Exact fixed-target quartic and upper bound

Write \(c\) for the sum of the two translations, and \(U,V\) for the two distinct nonzero squared centered critical values. The critical target quartic is
\[
 F(n)=C\left(((n-c)^2-U-V)^2-4UV\right)\in\mathbb Z[n],
\]
where the fixed nonzero integer \(C\) clears denominators. At a good prime (remove the finite set of denominator, discriminant and coefficient primes) the four geometric roots are distinct. An ordinary target whose \(F(n)\) is divisible by such a prime lies on exactly one mod-\(p\) root. Its unique \(p\)-adic lift \(\alpha_p\) has \(v_p(n-\alpha_p)=v_p(F(n))\): the other factors are units at the root, or use simple-root factorization over \(\mathbb Z_p\). The associated critical inputs are rational over \(\mathbb Q_p\) by the [signed-sum recovery formula](cauchy_pollock_mixed_nodes_frobenius_census_20261210.md). No root of \(F\) is an ordinary integer: the squares \(U,V\) are distinct nonsquares in \(\mathbb Q\), so rationality of a signed sum would force rationality of both critical summands.

For \(O+I\) there is a particularly small fixed target polynomial:
\[
 F(n)=(5(27n-4)^2+31)^2-120.
\]
This uses \(U=-30/3645\) and \(V=-1/3645\). The correspondence at 29 is a separate two-address law; adding its factor to \(B\) would change \(\log B\) by only \(O(\log\log X)\), using the integer quartic to bound each branch depth, and does not change the leading bounds.

At a contributing good prime write \(v=v_p(F(n))\ge2\). The analytic split-law factor is \(1+(1-1/p)(v-1)\le v\). For integers \(v\ge2\), \((\log v)/v\) has its unique maximum at \(v=3\), since it decreases for real \(v\ge e\) and \(\log 2/2<\log 3/3\). Set \(L=\log X\) and cut the primes at \(Y=L/(\log L)^3\). For all \(n\le X\), the primes up through \(Y\) contribute \(O(Y\log L)=o(L/\log L)\) to \(\log B\), using only \(v=O(L)\) and at most \(Y\) primes. Above \(Y\),
\[
 \sum \log v \le \frac{\log 3}{3\log Y}\sum v\log p
 \le \frac{\log 3}{3\log Y}\log|F(n)|
 \le \left(\frac{4\log3}{3}+o(1)\right)\frac{L}{\log L}.
\]
This is a uniform bound over \(1\le n\le X\) and does not use the ineffective fixed-set theorem.

There is also a stability statement for that upper constant, whether or not it is ever approached. Along a sequence attaining it, \(4L-o(L)\) of the quartic's available log mass must be on split primes above \(Y\). Of that mass all but \(o(L)\) must have valuation **exactly three**, by the strict uniform gap between the optimal efficiency and its second largest integer value \(\log 2/2\). For every fixed \(\eta>0\), the portion at primes greater than \(L^{1+\eta}\) must be \(o(L)\) as well: the denominator \(\log p\) there introduces the fixed efficiency loss \(1/(1+\eta)\). These conclusions follow from the same inequality keeping the deficit term in each class; they do not assume independence of polynomial divisibility.

## Lower bound via cubic-depth CRT

Take any positive-density set of good primes with at least one split node. For example [the Frobenius census](cauchy_pollock_mixed_nodes_frobenius_census_20261210.md) gives all four split on a set of density \(1/16\) by Chebotarev. Order its primes \(p_1,p_2,\ldots\); the prime number theorem for the set gives \(\sum_{i\le r}\log p_i=(1+o(1))r\log r\). At each choose a split node \(\alpha_i\) and impose \(n\equiv\alpha_i\bmod p_i^3\). This is one CRT class of modulus \(\exp((3+o(1))r\log r)\). For any fixed \(\eta>0\) take \(r=\lfloor(1-\eta)L/(3\log L)\rfloor\), so the modulus is less than \(X\) and there is a positive representative at most \(X\). The exponent cost is three digits per prime; no fourth digit is needed. Each chosen factor is at least \(3-2/p_i\); summing logarithms gives \(r(\log 3-o(1))\). Let \(\eta\to0\). Thus pushing many primes to depth three rather than striking just the fixed primes deeply is quantitatively advantageous.

## Replay and old-source transfer

This code chooses one \(O,I\) split critical pair per prime, lifts the original derivative equations, and checks the resulting ordinary integer against the quartic at every selected prime. It can use a geometric branch selector without assuming that every prime in a favorable root class has four split nodes.

~~~js

const mod=(x,q)=>(x%q+q)%q;
function inv(a,m){let [r,s,x,y]=[m,mod(a,m),0n,1n];while(s){const q=r/s;[r,s,x,y]=[s,r-q*s,y,x-q*y];}if(r!==1n)throw Error("nonunit");return mod(x,m);}
function lift(p,r,k,f){
 let m=p;
 for(let i=1;i<k;i++,m*=p){
  let hits=0n, z;
  for(let j=0n;j<p;j++)if(mod(f(r+j*m),p*m)===0n){hits++;z=r+j*m;}
  if(hits!==1n)throw Error("root was not simple");
  r=z;
 }
 return r;
}
function center(p,k,x0,y0){
 const q=p**BigInt(k);
 const x=lift(p,x0,k,t=>6n*t*t+1n),y=lift(p,y0,k,t=>15n*t*t-10n*t+2n);
 return mod(x*(2n*x*x+1n)*inv(3n,q)+y*(5n*y*y-5n*y+2n)*inv(2n,q),q);
}

function example(r){
 let n=0n, M=1n;
 const primes=[], used=[];
 for(let p=2;p<2000&&used.length<r;p++){
  if(primes.some(q=>q*q<=p&&p%q===0))continue;
  primes.push(p);
  if(p<=5||p===29)continue;
  const P=BigInt(p), ix=inv(3n,P), sq=new Set(Array.from({length:p},(_,i)=>i*i%p));
  const x=Array.from({length:p},(_,i)=>BigInt(i)).find(t=>mod(6n*t*t+1n,P)===0n);
  const y=x===undefined?undefined:Array.from({length:p},(_,i)=>BigInt(i)).find(t=>
       mod(15n*t*t-10n*t+2n,P)===0n && sq.has(Number(mod(-5n*ix*x*(t-ix),P))));
  if(y===undefined)continue;
  const Q=P**3n, a=center(P,3,x,y);
  n+=M*mod((a-n)*inv(M,Q),Q);M*=Q;used.push(P);
 }
 if(used.length!==r)throw Error("not enough primes");
 const q=27n*n-4n, F=(5n*q*q+31n)**2n-120n;
 if(used.some(p=>F%p**3n))throw Error("bad depth");
 return {primes:used.map(String),n:String(n)};
}
console.log([1,3,6,10].map(example));
~~~

- The [August residue tomography](https://github.com/eliottcassidy2000/math/commit/c719e6dda3ad85f5c4ee6b8b32724fa7987e342b) separates complete residue data from its top rung. Here the top local valuation controls a specific loss, but the Frobenius label is still required to select the split branch.
- The [October Hall chessboard audit](https://github.com/eliottcassidy2000/math/commit/02f50fc00717d253d009b950113a154a79eb6611) and the [prescribed marking discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796934343795059) suggested charging all successful positions against one resource, not assuming that each can consume its full marginal quota. In this instance the conserved resource is the integer quartic's logarithmic factor mass.
- The [November folded divisor exponent boxes](https://github.com/eliottcassidy2000/math/commit/25190cae19802e2ef93de72f4e302bc871b399a5) suggested optimizing the **discrete** valuation label before passing to a continuous asymptotic. The integer optimum 3, rather than the continuous stationary point \(e\), matters.
- The seminar's multicut Sidon analysis inspired separating small-prime contributions from joint large-prime cost, without opening an Erdős research lane.

Next: improve the constant gap for this particular quartic. A sufficient upper advance would rule out near-total concentration of its norm in split-prime valuation-three slots at polylogarithmic prime size. A generic fixed-set Subspace Theorem does not do this.
