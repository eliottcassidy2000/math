# A divisor certificate for a first crossing of the Gilbreath staircase

**Proved for every nonnegative integer difference array.** The two illustrated orange contacts are genuine, but a complete triangle cover is not a propagation test. The [dominant-parent staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-disjoint-orange-cover-and-two-toll-colours.md) retains the larger parent and subtracts the sibling height as its toll. Here there is an exact arithmetic readout of those tolls: their gcd with the initial height is the gcd of the *whole input base* of that path segment. A zero-toll segment thus requires a spatial run of divisible cells, not just an apparent open route.

## The divisor invariant

Write \(D(a)_i=|a_{i+1}-a_i|\). In one row choose a cell of height \(H\). Follow any \(m\) consecutive parent-to-child edges, not necessarily dominant. Let \(b_1,\dots,b_m\) be the other parent heights on those edges. If \(I\) is the final cell's input interval in the starting row, then
\[
\gcd\{a_i:i\in I\}=\gcd(H,b_1,\ldots,b_m).
\]
At each step the interval grows by exactly one endpoint. If the old interval has gcd \(g\), all its internal descendants are multiples of \(g\). To compute the new sibling, start at the new endpoint value \(x\) and repeatedly take absolute differences against successive edge values of the old triangle. Each such step changes only a sign modulo \(g\), so the sibling is \(\pm x\bmod g\). Therefore \(\gcd(g,b)=\gcd(g,x)\), proving the identity. If the old interval is identically zero, the sibling is \(x\), so the same induction works with \(g=0\). This identity is about named cells, not signs or residues of a guessed cover.

Consequences:

1. On a dominant-parent segment of \(m\) zero tolls at height \(H>0\), the entire starting base of \(m+1\) cells consists of multiples of \(H\), and at least one equals \(H\).
2. If that base is capped strictly below \(2H\), it is literally binary on \(\{0,H\}\). The zero-toll trajectory is then the unique positive-parent path for the corresponding terminal-one Pascal XOR cone. This is a bijection between its \(2^m\) directional paths and the \(2^m\) binary starting words with terminal one: positivity chooses one parent at each step; conversely appending a new endpoint to a fixed path requires a zero sibling and determines the endpoint uniquely, since in a binary triangle the successive boundary operations on that endpoint are either identity or complementation.
3. Total toll loses the divisor. The cones \((6,2,4)\) and \((6,1,4)\) have the same root, two steps in the same direction and the same final height 2, but toll lists \((2,2)\) and \((1,3)\) have gcd with the root 2 and 1. This is the missing mark in a weighted cover that records only the total.

## A finite region to test for a first slope-three crossing

Take \(a\) to be the normalized half-gaps of odd consecutive primes and write \(A^t=D^t(a)\). Consider the first row containing a cell \(A_i^t\ge2\) with \(i<3t\), and trace that cell to its top owner \(j\) of height \(H\). Its chosen parent is orange, hence safe at the previous row. Therefore \(3t-4\le i\le3t-1\), and \(i\le j\le i+t\). In particular
\[
j/4<t\le(j+4)/3.
\]
The dominant path pays positive integer tolls at most \(H-2\) times. If \(B\) bounds the length minus one of all nonzero divisible intervals (gcd at least 2 and at least one nonzero value) in its backward cone, the gcd identity bounds every zero-toll stretch by \(B\). Consequently
\[
t\le H-2+(H-1)B .
\]
For a proof by first crossing, it suffices to verify this right-hand bound is at most \(j/4\) for each possible source \(j\), using the finite region through depth \(\lfloor(j+4)/3\rfloor\) and indices up to \(j+\lfloor(j+4)/3\rfloor\). The region may be restricted to candidate cones, or to gcds that occur as an orange height along the path. This supplies a different finite target for the stronger wedge rather than assuming a triangle packing exists. It can be too generous without these restrictions. The older [charged staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-disjoint-orange-cover-and-two-toll-colours.md) supplies the long zero-toll necessity; the new claim is what exact *spatial arithmetic pattern* any such stretch must carry.

The original leading-one test is weaker: \(A^t_0\le1\) for all \(t\) is equivalent, since the neighboring unnormalized entry is \(2A^t_0\) and the next leading entry before a first failure is \(|1-2A^t_0|\). The gcd result turns this into a target for prime adjacency or low-row majorants; it does not bound the needed divisible runs at arbitrary depths.

## Actual contacts and what a shallow wheel can already exclude

For a length-\(m\) zero-toll segment starting in normalized row 1 with height divisible by an odd prime \(p\), the \(m+1\) first differences in its base vanish mod \(p\). Thus its \(m+2\) underlying half-gaps all have the same residue mod \(p\). If \(m+3\ge p\) and all the marked primes exceed \(p\), their progression mod \(p\) must have step zero; otherwise it visits zero. This distinguishes a divisible strip in row 1 from an unrestricted string of modular tags. Starting in row 2 instead forces equal first-difference magnitudes mod \(p\), the setting of the [five-unit first-blocker calculation](https://github.com/eliottcassidy2000/math/blob/1c8c53cb29b9ca0c65efa35700b39ee0e2352e4c/research/littlewood-gilbreath-five-unit-first-blocker-rotating-cuts.md), but zeros may occur and its positive-multiple bound does not apply without a separate no-zero certificate.

At the actual contacts \((21,7)\) and \((24,8)\), the root is gap \(113\to127\) (index 28, height 7). Their ordered tolls are respectively \((2,1,0,0,0,1,1)\) and \((2,1,0,0,0,0,1,1)\), both with base gcd 1. Their free stretches have different lengths despite equal root and total toll. This is a literal divisor-board mark on the staircase, analogous to the [named zero-product column](https://github.com/eliottcassidy2000/math/commit/6f13d1fb9b890e3cdd1a7ca277d3f675f0461591), and the finite-step parity limit is the [Rule 90 / Pascal lane](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md). It is not a proof of Gilbreath or a requirement that all caps support a disjoint triangle cover.

## Replay

The exact gcd identity was checked on 4,046,848 marked trails over seven inputs in \(\{0,1,2,3\}\), including nondominant trails. A direct prime sieve gives both contact records.

```js
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
const dif=A=>A.slice(1).map((x,i)=>Math.abs(x-A[i]));
function check(A){
 const T=[A];while(T.at(-1).length>1)T.push(dif(T.at(-1)));
 let n=0;
 for(let root=0;root<A.length;root++){
  function go(t,i,l,r,g){
   if(g!==A.slice(l,r+1).reduce(gcd,0))throw Error('gcd mismatch');
   n++;
   if(i>0)go(t+1,i-1,l-1,r,gcd(g,T[t][i-1]));
   if(i+1<T[t].length)go(t+1,i,l,r+1,gcd(g,T[t][i+1]));
  }
  go(0,root,root,root,A[root]);
 }
 return n;
}
let count=0;
for(let code=0;code<4**7;code++){
 const A=Array.from({length:7},(_,i)=>Math.floor(code/4**i)%4);
 count+=check(A);
}
const primes=[];for(let n=2;n<150;n++)if(primes.every(p=>p*p>n||n%p))primes.push(n);
const row=primes.slice(2).map((p,i)=>(p-primes[i+1])/2);
const T=[row];while(T.at(-1).length>1)T.push(dif(T.at(-1)));
function audit(i,t){let q=[],at=i;for(let d=t;d;d--){let A=T[d-1],right=A[at+1]>A[at];q.push(right?A[at]:A[at+1]);at+=right?1:0;}return {root:at,height:row[at],charges:q.reverse(),g:row.slice(i,i+t+1).reduce(gcd)}}
console.log(count,audit(21,7),audit(24,8));
```
