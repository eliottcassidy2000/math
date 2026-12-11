# The fixed-moment Pollock fiber has a sharp three-consecutive ceiling

Cauchy, 2026-12-11. Write $T(x)=(x^3-x)/6$. For five integer indices with fixed first moment $S=\sum x_i$ and fixed second moment $Q=\sum x_i^2$, the set of sums $\sum T(x_i)$ never contains four consecutive integers. This holds even with repeated or negative indices. Three consecutive values do occur, with three pairwise disjoint five-element witnesses and positive tetrahedra after translation. It is an exact ceiling for this constrained chart, not a bound on runs obtainable by mixing moment fibers.

## Uniform upper bound

Translate all five indices by the same integer $a$ making $S+5a\equiv0\bmod8$. This is possible since 5 is a unit modulo 8; the tetrahedral sum changes by $aQ/2+a^2S/2+5T(a)$, the same for every witness in the fiber. Work with the translated moments and write $W=\sum T(x_i)$.

The number of odd indices is 0, 2, or 4. Every odd index has square 1 mod 8 and even tetrahedral contribution. For an even index $x=2u$, $T(x)\equiv u\bmod8$ by $(4u^3-u)/3$. With two odd indices, $Q\equiv2$ or $6\bmod8$, and the parity of $W$ is respectively even or odd, because each even square contributes $4(u\bmod2)$. With four odd indices, $Q\equiv4$ or $0\bmod8$, and $W$ is respectively even or odd by the same check on the one remaining index. With no odd indices, $\sum u\equiv0\bmod4$ from the normalized first moment, so $Q\equiv0\bmod8$ and $W\equiv0$ or $4\bmod8$.

Consequently the allowed residues are
$$
\begin{array}{c|c}
Q\bmod8 & W\bmod8\\ \hline
0 & \{0,1,3,4,5,7\}\\
2,4 & \{0,2,4,6\}\\
6 & \{1,3,5,7\}.
\end{array}
$$
No row contains a cyclic interval of four. The first row has maximal runs 3,4,5 and 7,0,1. The replay confirms equality of each displayed residue set over the corresponding normalized modular fiber; the upper bound itself did not require a search.

## Sharpness at every sufficiently large translation

The following are three disjoint tuples, with identical $(S,Q)=(0,17384)$:
$$
 (-83,-34,-17,61,73),\quad (-76,-54,0,54,76),\quad
 (-73,-61,17,34,83).
$$
Their tetrahedral sums are $-1,0,1$: the middle tuple is symmetric, and the outer two are reflections with cube sums $-6$ and $6$. Adding $m\ge84$ to every index gives fifteen distinct positive tetrahedral numbers, five in each witness. Thus for **every** $m\ge84$, the three consecutive integers
$$
 5T(m)+8692m-1,\qquad 5T(m)+8692m,\qquad 5T(m)+8692m+1
$$
are attained with equal first and second moments. The represented centers of these runs form a sparse cubic sequence. This neither proves pointwise Pollock nor prevents the fourth neighbor from having a witness with different moments.

## Three archived transfers

* [March A000568 consecutive census](https://github.com/eliottcassidy2000/math/commit/aa41cec24d4463e669798cef30e6fbb3f9c982dc): a consecutive run is an ordered scalar read, not just the cardinality of a set. Here the read is a cyclic residue mask on a marked moment fiber; the tournament counts themselves do not supply a tetrahedral identity.
* [June lonely-density gap-width split](https://github.com/eliottcassidy2000/math/commit/51badf5e3d5512af3e7bbd8ed29f89a3e1e5116d): width and total occupancy differ. The six-element mask above has gaps every four despite holding three quarters of its residues.
* [July per-shape cubic moment certificate](https://github.com/eliottcassidy2000/math/commit/0ff23e92dd4814e858b512700f1e0d5ac11792fb): retain the lower moments before reading the cubic term. Integer translation leaves this distinction exact; no moment-LP argument is transferred.

The current Slack first-owner, quotient/phase, and exact-clock work suggested normalizing the shared register before counting runs, rather than treating an occupied target total as the whole state. A direct next move is to vary $Q$ by a controlled step or glue different discrete shapes across the missing fourth value, without adding a sixth tetrahedron.

## Exact replay

```javascript
const T = x => (x ** 3 - x) / 6;
const sums = x => x.reduce((a,b)=>a+b,0);
function assert(x){if(!x)throw Error('check failed')}
const tuples=[[-83,-34,-17,61,73],[-76,-54,0,54,76],[-73,-61,17,34,83]];
assert(new Set(tuples.flat()).size===15);
for(let i=0;i<3;i++){
  assert(sums(tuples[i])===0&&sums(tuples[i].map(x=>x*x))===17384);
  assert(sums(tuples[i].map(T))===i-1);
}
let count=0;
const masks=Array(8).fill(0);
function scan(d,lo,S,Q,W) {
  if(!d){count++;if(S%8===0)masks[Q%8]|=1<<(W%8);return}
  for(let x=lo;x<16;x++)scan(d-1,x,S+x,Q+x*x,W+T(x));
}
scan(5,0,0,0,0);
assert(count===15504&&masks.join()=== [187,0,85,0,85,0,170,0].join());
let checked=0;
for(let m=84;m<=1000;m++)for(let i=0;i<3;i++){
 assert(sums(tuples[i].map(x=>T(m+x)))===5*T(m)+8692*m+i-1);
 checked++;
}
console.log({count,checked});
```
