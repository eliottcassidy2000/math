# Erdős #49: a Hall test for prime replacement and an exact square obstruction for thin families

The [Conjectures.io exact variant of Erdős #49](https://conjectures.io/problems/erdos49-erdos-49-variants-primes-maximal) asks whether the primes are largest for **strictly** increasing totients. [Tao's theorem](https://arxiv.org/abs/2309.02325) settles the main asymptotic, not exact extremality. The [prime-square obstruction in his Proposition 4.1](https://arxiv.org/pdf/2309.02325#page=16) suggests a reverse test: what other composites can really buy more than the primes they displace? Here is an exact Hall condition and a restricted family in which every source of unbounded excess is a prime square.

## Exact interval criterion

For each composite $c\le N$, define its blocking primes
\[
 I(c)=\{p\ \text{prime}:\ \varphi(c)+1\le p<c\}.
\]
These are exactly the primes that cannot coexist with it in a strict totient chain. Primes above $c$ are automatically compatible. The optional element 1 may be replaced by 2 in any strict chain on $[1,N]$ for $N\ge2$, since they have the same totient and cannot both occur.

For a strict composite chain $c_1<\cdots<c_m$, there is a way to assign **distinct** blocking primes to all its members if and only if
\[
 j-i+1\ \le\ \pi(c_j-1)-\pi(\varphi(c_i))
 \qquad (1\le i\le j\le m).
\]
In particular the exact prime-extremality conjecture is equivalent to this interval test on every strict composite chain. This is not a test on the composite counts alone: both the size coordinate and the totient coordinate enter its endpoints.

To prove it, if the inequality fails the whole indicated subchain has too few blocking primes. In the other direction, suppose Hall fails on some subfamily. Separate the union of its blocking primes into maximal consecutive intervals **in prime-index space**. Any empty blocker set gives the inequality's failure for a singleton. Otherwise each participating blocker interval lies entirely in one component, and some component holds more participating composites than primes. Because left and right endpoints are weakly increasing along the original chain, extending to every chain index between the first and last participants of this component adds no blocking prime outside its span. The span runs precisely from the first left endpoint through the last right endpoint. This gives the asserted inequality failure on a consecutive subchain. A chain violating Hall beats the primes after selecting the deficient subset and retaining every nonblocking prime. Conversely, if a full strict chain beats the primes, its selected composites already outnumber all their blocking primes. This proves both directions.

## A sparse-family criterion: reduce the excess to prime squares

Let
\[
 E(N)=\#\{p:\ p\ \text{prime},\ p^2\le N,\ I(p^2)=\varnothing\}.
\]
For every family that permits the primes and all prime squares, the strict maximum is at least $\pi(N)+E(N)$. In fact the intervals $I(p^2)$ are pairwise disjoint: if $p<q$ then $p^2<(q-1)q+1$. Also the prime squares themselves have increasing totients. Hence all $E(N)$ isolated squares can be inserted simultaneously, including in the same chain as every prime. This uses the actual blocker interval $[p^2-p+1,p^2)$, not a larger square-to-square gap.

For an upper bound, choose a fixed $7/12<\theta<1$. Suppose every other sufficiently large allowed composite $n$ has $n-\varphi(n)\ge n^\theta$, and the number of such other composites in $[n-n^\theta,n]$ is $o(n^\theta/\log n)$ uniformly as $n\to\infty$. Then the restricted strict maximum is
\[
 \boxed{\ \pi(N)+E(N)+O(1)\ } .
\]
The constant depends on the family and the fixed cutoff, not on $N$. Reserve one blocking prime for each nonisolated prime square. At large $n$ use a terminal interval immediately below $n$ of length $\lfloor n^\theta\rfloor-2$ inside $I(n)$. The [short-interval prime number theorem of Huxley](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0015/PPN356556735_0015.pdf#page=173) gives $\gg n^\theta/\log n$ primes there (use any fixed exponent between $7/12$ and $\theta$). At most $O(\sqrt n)$ reserves can occur, since a reserved prime below $n$ belongs to a square at most $2n$. Process the other allowed composites in increasing order, greedily assigning a distinct prime in their terminal interval. If a previously assigned prime lies in the current interval, its assigned composite is larger than that prime but smaller than $n$. Thus the number of such earlier assignments is bounded by the **local** composite count, not the total past count. The remaining primes suffice. This constructs a single injection for all the permitted large nonexceptional composites, even without requiring them to form a chain. Restrict it to any actual chain; each charged prime is absent. Only the isolated squares and a bounded initial segment can add surplus.

### Two applications

1. **All perfect powers.** A perfect power not a prime square has a prime divisor at most $n^{1/3}$: if the exponent is at least three this is immediate, and if the exponent is two with composite base there is a prime divisor at most $n^{1/4}$. Hence the defect is at least $n^{2/3}$. In $[n-n^\theta,n]$, counting possible bases separately by exponent gives $O(n^{\theta-1/2}\log n+\log n)$ perfect powers, by the mean value theorem; overcounting different representations is fine. Take $7/12<\theta<2/3$. Thus primes plus **all** perfect powers have strict optimum $\pi(N)+E(N)+O(1)$ unconditionally. In the subfamily of primes and prime squares alone the formula has **no** $O(1)$, by the disjoint reservation argument. For the restricted perfect-power family, bounded surplus is therefore equivalent to eventual nonemptiness of the prime-square blocker intervals.

2. **Large repeated prime factors away from the square-root defect scale.** The same conclusion still holds if one adds every composite $n$ with some $p^2\mid n$, $p\ge n^\eta$ for fixed $\eta>0$, and defect at least $n^\theta$ (take the same $\theta\in(7/12,2/3)$ if perfect powers are included). In a terminal interval near $n$, the local contribution is $O(n^\theta n^{-\eta}+\sqrt n)$: sum the bound $1+n^\theta/p^2$ for $p\gg n^\eta$ and $p\le\sqrt n$, using the integer reciprocal-square tail. This is small enough for the same greedy matching. In particular this includes every number having a cube divisor of a prime at least $n^\eta$.

There is also an elementary boundary observation: for $n\ge64$, the only composites with $n-\varphi(n)<2\sqrt n-1$ are prime squares. Indeed a number with at least three prime factors counted with multiplicity has defect at least $n^{2/3}$; a product of two distinct primes has defect $p+q-1\ge2\sqrt n-1$. The other branch is the actual prime-square layer. The general #49 conjecture remains open, in particular for chains mixing unrestricted composites in ways the sparse matching does not cover.

Archive crossovers: [the exact Hall interface](https://github.com/eliottcassidy2000/math/commit/d0e028bbb5e4596ff78397b534d9395f303eea2f) suggests retaining the first genuine multirow deficiency; [the marked fixed-offset prime sieve](https://github.com/eliottcassidy2000/math/commit/abc82a27a97022a058e5baf083f2d00b9eaf36a0) suggests reserving one local bank before choosing a second; [the Fermat valuation split](https://github.com/eliottcassidy2000/math/commit/3f1efcc39c13211dca5cfea4ae92e3a18901b019) motivates keeping prime-square and higher-multiplicity branches separate.

## Replay

The script matches all 1,551 distinct perfect powers through two million to blocking primes, including reservations for every prime square. An independent strict longest-increasing-subsequence computation checks all full prefixes through the same cutoff; this finite observation is not a global certificate. The near-square defect implication is also checked on those integers.

~~~js
const N=2000000;
const phi=Uint32Array.from({length:N+1},(_,i)=>i), ip=new Uint8Array(N+1),pi=new Uint32Array(N+1),P=[];
for(let p=2;p<=N;p++)if(phi[p]===p){ip[p]=1;P.push(p);for(let v=p;v<=N;v+=p)phi[v]-=phi[v]/p;}
for(let n=1;n<=N;n++)pi[n]=pi[n-1]+ip[n];
const square=new Uint8Array(N+1),pp=new Uint8Array(N+1);
for(let a=2;a*a<=N;a++){
 if(ip[a])square[a*a]=1;
 for(let v=a*a;v<=N;v*=a)pp[v]=1;
}
const used=new Uint8Array(P.length);let empty=0,assignments=0;
function reserve(n){
 const a=pi[phi[n]],b=pi[n-1];
 for(let i=a;i<b;i++)if(!used[i]){used[i]=1;assignments++;return true;}
 return false;
}
for(let n=4;n<=N;n++)if(square[n]&&!reserve(n))empty++;
for(let n=4;n<=N;n++)if(pp[n]&&!square[n]&&!reserve(n))throw Error("power match");

// Independent exact strict LIS, including the choice 1.
const tails=[];let max=0,near=0;
for(let n=1;n<=N;n++){
 const f=phi[n];let a=0,b=tails.length;
 while(a<b){const z=(a+b)>>1;if(tails[z]<f)a=z+1;else b=z;}
 tails[a]=f;
 if(n>=2)max=Math.max(max,tails.length-pi[n]);
 if(n>=64&&!ip[n]&&(n-f+1)**2<4*n){if(!square[n])throw Error("near-square form");near++;}
}
if(max!==0||empty!==0)throw Error("prefix excess");
console.log({N,primeCount:P.length,matchingAssignments:assignments,nearSquareCases:near,max});
~~~
