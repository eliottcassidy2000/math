# Erdős #39/#40: a cut bound for exact sums in affine digit sets

**PROVED, restricted.** A binary affine \(k\)-flat in \(n\) positions contains a sum with at least
\[
2^{\max(0,\lceil(103k-46n)/76\rceil)}
\]
ordered representations. At \(k=n/2\) the exponent is at least \(11n/152\), rather than \(n/16\) from the independent-bit bias alone. A rate strictly above \(46/103\) forces exponentially many representations. This rules out sufficiently large affine patches in bounded-representation candidates for [Erdős #40](https://www.erdosproblems.com/40) and, in particular, in dense Sidon candidates for [Erdős #39](https://conjectures.io/problems/erdos39-erdos-39). It says nothing about whether an arbitrary dense set has such a patch.

## 1. Combine systematic bias and a weighted cut

Let \(C\) be the underlying binary linear code. Drop its constant-zero coordinates for the moment; write \(N\le n\) for the resulting active length. Put the generator in a basis with \(k\) selected unit columns. Among the other \(N-k\) columns, let \(H\) count the columns with weight at least three, with multiplicity.

For one lower bound on the maximum codeword weight \(W\), choose the \(k\) message bits independently with mean sign \(-1/2\). For a column of generator weight \(d\), the expected sign is \((-1/2)^d\). The \(k\) selected columns contribute \(-k/2\); any remaining column of weight one or two contributes at most \(1/4\); any high column contributes at most \(1/16\), since all the odd exponents contribute negatively. Therefore
\[
W-\frac N2\ \ge\ \frac{3k-N}{8}+\frac{3H}{32}.
\tag{1}
\]

For a second bound, keep only the columns of weights one and two. Make a graph on vertices \(0,1,\dots,k\), with a unit column at \(i\) giving edge \(0i\), and a weight-two column at \(i,j\) giving edge \(ij\). Parallel edges become positive integer weights. The graph is connected because the selected basis gives every \(0i\). A cut with vertex 0 on the zero side reads exactly the weight on these \(N-H\) columns. The [weighted Poljak–Turzík cut bound](https://doi.org/10.1016/0012-365X(86)90192-5) guarantees a cut of weight at least half the total edge weight plus a quarter of a minimum spanning tree's weight. The latter weight is at least \(k\). High columns can't subtract weight, so
\[
W-\frac N2\ \ge\ \frac k4-\frac H2 .
\tag{2}
\]
This step uses the weighted theorem, not the simple-graph theorem with parallel edges silently removed.

The convex combination \(16/19\) times (1) and \(3/19\) times (2) cancels \(H\) exactly. Thus
\[
W\ \ge\ \frac{30N+27k}{76}.
\tag{3}
\]
The two inequalities separately can be stronger for an actual generator. The all-one *message* also gives \(W\ge k\) directly. For comparison, a direct sum of one binary \([3,2]\) simplex and one \([7,3]\) simplex has length ten, dimension five, and maximum weight six; repeating this puts an upper bound \(0.6N\) on any unconditional maximum-weight guarantee at rate \(1/2\). This is a benchmark for the weight step, not an upper bound for the representation count.

## 2. Convert the support to a single exact sum

Choose \(w\in C\) of weight \(W\). For every \(x\) in the affine flat, the word \(x\oplus w\) is also in the flat. The paired coordinate sums are 1 on the support of \(w\). Off that support they depend only on the outside word, of which there are at most \(2^{N-W}\) possibilities (inactive bits are fixed). Thus among \(2^k\) ordered pairs a single pattern of coordinate sums has at least \(2^{k-N+W}\) pairs. Binary evaluation takes that pattern to a single integer sum even when the output has carries. Apply (3), note that \(N\le n\), and use the trivial bound of one if the exponent is negative. Exponents using the actual \(N,W\) are integers, so rounding (3) upward is valid.

The same proof also works if a set contains just a fraction \(\delta>1/2\) of a specified affine patch: at least \((2\delta-1)2^k\) of the ordered pairs \((x,x\oplus w)\) are still present, by the intersection bound for the patch and its translate. In a \(B_2[G]\) set (at most \(G\) unordered representations) an entire \(k\)-flat can occur only if \(103k\le 46N+76\log_2(2G)\). For a patch of relative density \(\delta>1/2\), replace \(2G\) here by \(2G/(2\delta-1)\).

## 3. Conflict-graph guards

Suppose the affine flat consists of independent-set indicators of a specified conflict graph \(G\). Two adjacent variable positions must have equal nonzero generator columns and complementary affine constants: distinct nonzero columns give all four patterns, including \(11\). Thus each connected component on variable positions has a single flip form; its affine coordinates alternate. Keep one representative per component, giving an affine \(k\)-flat of active length \(r\le\alpha(G)\). On a component flipped by \(w\), every original coordinate sums to 1 across the two words. On an unflipped component the outside representative determines every original coordinate. Hence the argument works on the representatives and lifts back to the exact same full coordinate-sum pattern. With the elementary \(W\ge k\) as well, one obtains the bound
\[
2^{\max(0,\,2k-r,\,\lceil(103k-46r)/76\rceil)}
\]
on the number of ordered word pairs. This improves the simple guarded exponent at rates \(k/r<30/49\) when the new exponent is positive. The claim counts ordered integer pairs for any injective additive digit evaluation on the guarded words, including binary and canonical Zeckendorf evaluation. Without injectivity the statement is only about word pairs.

## Exact small control

For each \(1\le k\le4\) and \(k\le N\le 2k\), put a chosen information set at the first \(k\) columns and enumerate the remaining nonzero column multisets. Test the maximum weight by direct enumeration of all messages. Coordinate order can be discarded for this weight test only, not for integer evaluation. At \(N=2k\), the four checked family sizes are \(1,6,84,3060\), with respective minimum maxima \(2,3,4,5\).

~~~js
const out=[];
const pop = x => x ? (x&1) + pop(x >>> 1) : 0;
for (let k=1;k<=4;k++) for (let n=k;n<=2*k;n++) {
  const cols=Array.from({length:k},(_,j)=>1<<j);
  let checked=0, smallest=n;
  function test(low) {
    if(cols.length<n) {
      for(let x=low;x<(1<<k);x++){cols.push(x);test(x);cols.pop();}
      return;
    }
    let maximum=0;
    for(let m=0;m<(1<<k);m++)
      maximum=Math.max(maximum,cols.reduce((s,x)=>s+(pop(m&x)%2),0));
    if(76*maximum<30*n+27*k)throw Error("weight bound");
    smallest=Math.min(smallest,maximum);
    checked++;
  }
  test(1);
  if(n===2*k) out.push([n,k,checked,smallest]);
}
console.log(out);
~~~
