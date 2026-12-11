# Short-cell variance: two marked cutoffs and the sharp exponent three

**Proved** upper bound for bounded local pair weights and matching lower bound for the explicit sliding window below. No claim about the first arithmetic alias in a sparse support, or about convergence in probability at the critical width.

This refines [Kaczynski's height cap](https://github.com/eliottcassidy2000/math/commit/3611528146bb5ba21933c55e97718d521c0bd99e) and uses [Euler's near-diagonal no-alias window](https://app.slack.com/archives/C0CR5PHT4LR/p1797017245620199). [Nemenyi's first-alias calculation](https://github.com/eliottcassidy2000/math/commit/ff94b66db6a98ad548c49f5ac9fc25ff92ee084c) concerns the full ratio bank; the variance result here stays below its first-alias region. The second cutoff follows from keeping the denominator in the reduced address, not just the relative gap.

## Statement

For prime q, average over the characters modulo q. Let T=log Y, and take Y² <= c q(1+T)^A with c sufficiently small depending on the fixed width constant and A>0. Consider a real short-cell energy with diagonal part deterministic and off-diagonal part

    E(chi) = sum_(1<=n<m<=Y) w(n,m) mu(n)mu(m) [chi(n/m)+chi(m/n)],

where |w(n,m)| <= C/m, with zero weight unless (m−n)/m <= C/(1+log m)^A. Thus the q-side is finite; the width condition implies exact alias-free orthogonality of distinct reduced ratios (including orientations) in the stated range. For these upper bounds any bounded-multiplicity adjacent-cell model satisfying those conditions is allowed.

The variance of E/T is bounded above, uniformly as Y tends to infinity, by a constant times

    T^(1−A)             0<A<3
    log(T)/T²           A=3
    T^(−2)              A>3.

These are also matching orders for the sliding kernel with w(n,m)=1/m when (m−n)/m <= eta/(1+log m)^A and zero otherwise, with any fixed eta>0. All assertions hold for the ensemble with the principal character excluded too. In particular the sliding kernel has variance bounded below by a positive constant at A=1, so cannot concentrate in L². This does not preclude convergence in probability. At A=2 the improved variance is O(1/T), with no log T loss. For the sliding kernel at A>3 the *unnormalized* variance converges to a finite positive constant.

## Upper bound: clip gap and height together

Write n=kd, m=ke with d<e coprime, s=e−d, and u=1+log e. Ignoring possible cancellations and using the weight bound the absolute coefficient for d/e is at most

    const/e · min(1+T, (e/s)^(1/A)) · 1_{s/e<=C/u^A}.

The indicator comes from k>=1: if the reduced address itself is too wide, there is no copy at any height. For alias-freeness, both entries of a ratio are <=Y and their gap is O_A(Y/(1+log Y)^A) for large Y. Thus the cross-difference of any two addresses, even in opposite orientations, is O_A(Y²/(1+log Y)^A), below q once c is small. Also Y<q in this asymptotic range. Distinct diagonal-free unit characters on the uniform character ensemble are orthogonal; the variance is the sum of the squared coefficients, twice the sum over d<e.

A right-endpoint integral bounds the sum of squares at each e by a constant times

    (1/e) integral_0^{min(1,C/u^A)} min((1+T)^2, x^(−2/A)) dx.

If A<2, the integral extended to 1 is O_A(T^(2−A)), so the unnormalized bound is O_A(T^(3−A)). At A=2, cutting at x=(1+T)^(−2) bounds it by O(1+log((1+T)/u)); summing against 1/e is O(T). For A>2, integrate x^(−2/A) up to the reduced-address cutoff: the bound is O_A(u^(2−A)). Integrating that against d(log e) gives the threshold 3. Deleting the principal character multiplies the unconditional upper centered second moment by at most (q−1)/(q−2).

## Lower bound: copies of a reduced address have one sign

In the sliding model,

    mu(kd)mu(ke) = mu(d)mu(e) · mu(k)^2 · 1_{(k,de)=1}

when d,e are coprime and squarefree, and there are no contributions otherwise. Thus copies cannot cancel. Fix a large dyadic shell E<=e<2E, write L=log E, and restrict to 1<=s<=H=floor(c0 E/(1+L)^A), with c0 small enough depending on eta,A. Provided E<=Y^(1/2), every squarefree k<=E^(1/4) coprime to de gives a valid copy: ke<=Y for large Y, and its allowed relative width is at least a constant times (1+L)^(−A).

There are unconditionally ≫_A EH pairs in this rectangle with d,e squarefree and coprime, and with sum_{p|de} 1/p bounded by an absolute constant. Here is an elementary uniform argument. Fix P so large that a small absolute multiple of sum_{p>P}1/p² is below 1/4. In the rectangle impose e=1 and s=0 modulo M=product_{p<=P}p. For larger primes, count p² dividing e or e−s by fixing s and counting an arithmetic progression of step Mp² for e. Summing the endpoint errors gives O_M(H sqrt(E)), which is o(EH); the leading bad fraction is bounded by 2 sum_{p>P}1/p². To count p dividing both, it must divide s, hence p<=H. The number is bounded by (E/(Mp)+1)(H/(Mp)+1); all the errors summed are o(EH), and the leading fraction is at most sum_{p>P}1/p². Finally, on the same residue box the average of sum_{p>P,p|e(e−s)}1/p is at most 2 sum_{p>P}1/p²+o(1), by again fixing s and counting e. Markov and the union bound leave a positive fraction of this fixed box.

For these pairs the density of squarefree k coprime to B=de is

    C(B) = (1/zeta(2)) product_(p|B) (1+1/p)^(−1) ≫ 1.

Precisely, counting up to X gives C(B) X + O(2^omega(B) sqrt(X)): expand the squarefree condition in square divisors up to sqrt(X), and count coprimes of their quotients using finite inclusion-exclusion over primes dividing B; bounding the infinite square-divisor tail gives the same error. The elementary bound 2^omega(B)=E^o(1) for B<=4E² follows by bounding the number of small prime divisors by a constant and charging any larger prime divisor an arbitrarily small exponent of B. Consequently over X between E^(1/8) and E^(1/4) partial summation gives harmonic mass ≫ log E, uniformly over the good pairs. Each such noncancelling ratio contributes squared coefficient ≫ L²/E², so the shell supplies ≫ L^(2−A). The dyadic shells through E<=Y^(1/2) give the stated three lower orders. For A>3 every ratio coefficient has monotone absolute magnitude as Y grows, and the proved summable majorant gives convergence to a positive squared-coefficient sum.

The principal value has absolute size O_A(Y/(1+T)^A) from counting the possible partners of each m (split the sum at sqrt Y, then use log m >=T/2). With unconditional mean zero for E, its variance contribution is O_A(Y²/(q(1+T)^(2A)))=O_A((1+T)^(−A)), negligible compared with every unnormalized variance lower order. The usual two-component variance identity, with the nonprincipal mean equal to minus the principal value divided by q−2, proves the lower bounds and the limit for the nonprincipal ensemble.

## Finite replay

The replay uses an integer log-width variant, rational weights with a common BigInt denominator, and q=65537. It independently compares the variance numerator by matching all cross-determinants mod q against the reduced-ratio squared-coefficient formula. It also checks the same-sign fact on every surviving pair (783 pairs, 1,269,404 cross comparisons). This is a finite algebra check, not a numerical estimate of the limiting constants.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function mu(n){let v=1;for(let p=2;p<=n;p++)if(n%p===0){n/=p;if(n%p===0)return 0;v=-v;}return v;}
let pairs=0,comparisons=0;
for(const Y of [40,80,160])for(const A of [1,2,3,4]){
 let D=1n;for(let i=2n;i<=Y;i++)D=D/gcd(D,i)*i;
 const C=new Map(), bank=[], p=65537;
 for(let m=2;m<=Y;m++)for(let n=1;n<m;n++){
  if((m-n)*(1+Math.ceil(Math.log2(m)))**A>m)continue;
  let s=mu(m)*mu(n);if(!s)continue;
  let k=gcd(m,n), r=n/k,e=m/k;
  if(s!==mu(r)*mu(e)||gcd(k,r*e)!==1)throw Error("sign");
  let c=BigInt(s)*D/BigInt(m);
  for(const [x,y] of [[n,m],[m,n]]) {
   const h=gcd(x,y),key=(x/h)+"/"+(y/h);
   bank.push([x,y,c]); C.set(key,(C.get(key)??0n)+c);
  }
  pairs++;
 }
 let trace=0n;
 for(const [a,b,c] of bank)for(const [x,y,v] of bank){
  if((a*y-b*x)%p===0)trace+=c*v;
  comparisons++;
 }
 const closed=[...C.values()].reduce((a,c)=>a+c*c,0n);
 if(trace!==closed)throw Error("orthogonality");
}
console.log({pairs,comparisons});
```
