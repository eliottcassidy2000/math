# Exact reflected 00100 flag: the minimum infinite height cap is 14

The exact terminal row is \((0,0,1,0,0)\), not just its parity word. There is a single nested reverse history at every depth with all values in \([0,14]\), following the **reflected** parity lineage. Every nonterminal comparison with an odd difference rises. The [existing cap-13 projection certificate](https://github.com/eliottcassidy2000/math/blob/30765586ef510f103db7f068d2d5f9883e25c294/research/gilbreath-isolated-flag-even-padding-linear-growth.md) excludes cap 13 through depth 26 for this exact terminal row, so 14 is optimal for an infinite lift. The broader class of arbitrary integer terminal rows is not being minimized here.

This uses an eight-phase boundary. A four-phase boundary [cannot work below 16](https://github.com/eliottcassidy2000/math/blob/0084ec48e7b038d0feb4f302573bca6c2285edda/research/heraclitus_gilbreath_reflected_flag_no_four_phase_below_sixteen_20261216.md). The [parallel height-16 reflected construction](https://github.com/eliottcassidy2000/math/blob/842b7f1b2beedfd77dcf7e75630b2729a0089cef/research/weil-gilbreath-reflected-flag-bounded-sixteen-lift.md) uses a different exact terminal row \((0,0,1,0,2)\) and inspired making the spatiotemporal padding explicit.

## The construction

Write every row from its original left edge: first three entries \(P(t)\) and then even columns \(C_0(t),\ldots,C_{t+1}(t)\). Put \(P(0)=(0,0,1)\), \(P(1)=(1,1,1)\); starting at \(t=2\), use the following absolute phase table (column index is \(t\bmod8\)):

~~~text
phase   0       1       2       3       4       5       6       7
P       0,2,5   1,1,3   1,2,3   0,1,3   4,4,5   1,5,1   1,2,7   2,3,1
C0      6       8       6       6       8       6       8       8
C1      14      14      14      0       14      14      14      0
C2      14      0       0       14      14      0       0       14
C3      0       14      0       14      0       14      0       14
C4      14      14      14      14      14      14      14      14
~~~

For \(j=0,\ldots,4\), use these prefixes from the first visible time \(\max(0,j-1)\) up to but not including \(t=j+3\), and only then use the phase table above:

~~~text
j    prefix
0    0,2,4
1    0,2,6,10
2    2,4,4,4
3    2,0,0,4
4    2,0,4,4
~~~

For \(j\ge5\), the first four visible entries (beginning at time \(j-1\)) are the vector indexed by \((j-5)\bmod4\):
\[
 (2,4,8,10),\quad (2,4,2,10),\quad
 (6,6,8,10),\quad (0,2,2,10).
\]
After these four entries, \(C_j(t)=0\). This is a moving diagonal strip, not a layer of rounding or parity substitution.

## Verification for all depths

The required padding identity is
\[
 |C_{j+1}(t+1)-C_j(t+1)|=C_j(t)
 \qquad(t\ge\max(0,j-1)).
\]
For \(j=0,\ldots,4\), verify the finite initial entries and eight phases; thereafter the two sides use exactly the same period-eight phase on both sides of the equation. At \(j=4\), the next column has the specified transient then goes to zero. For \(j\ge5\), let \(r=t-(j-1)\) and let \(V_i\) be the four displayed vectors extended by zeros. The identity says
\[
 |V_{i+1}(r)-V_i(r+1)|=V_i(r)
\]
for \(i\bmod4\). Check \(r=0,1,2,3\) directly; for all subsequent \(r\) both sides are zero. All padding differences are even.

For the first three comparisons, absolute differences of the three leading entries and the first even column at \(t+1\) give \(P(t)\), and differences that are odd have positive orientation. The finite checks are \(t=0,1,2\) and the eight phases thereafter; \(P\) and \(C_0\) use the same absolute phase. At \(t=0\) the row really is \((0,0,1,0,0)\). The first four predecessor rows are:
~~~text
1 1 1 2 2 2
1 2 3 4 6 4 2
0 1 3 6 10 4 0 2
4 4 5 8 14 4 0 0 2
~~~

The formulas were also replayed for 1,200 reverse depths (725,400 integer comparisons, maximum 14). For completeness, a short verifier that additionally checks the structural finite cases can use:

~~~js
const P=[[0,2,5],[1,1,3],[1,2,3],[0,1,3],[4,4,5],[1,5,1],[1,2,7],[2,3,1]];
const phase=[[6,8,6,6,8,6,8,8],[14,14,14,0,14,14,14,0],[14,0,0,14,14,0,0,14],
 [0,14,0,14,0,14,0,14],[14,14,14,14,14,14,14,14]];
const prefix=[[0,2,4],[0,2,6,10],[2,4,4,4],[2,0,0,4],[2,0,4,4]];
const strip=[[2,4,8,10],[2,4,2,10],[6,6,8,10],[0,2,2,10]];
const C=(j,t)=>j<5
 ? (t<j+3?prefix[j][t-Math.max(0,j-1)]:phase[j][t%8])
 : (strip[(j-5)%4][t-(j-1)]??0);
const head=t=>t===0?[0,0,1]:t===1?[1,1,1]:P[t%8];
const row=t=>[...head(t),...Array.from({length:t+2},(_,j)=>C(j,t))];
let checked=0,M=0,a=row(0);
for(let t=1;t<=1200;t++){
 const b=row(t); M=Math.max(M,...b);
 for(let i=0;i<a.length;i++){
  if(Math.abs(b[i+1]-b[i])!==a[i]||(a[i]%2&&b[i+1]<b[i]))throw Error([t,i]);
  checked++;
 }
 a=b;
}
if(checked!==725400||M!==14)throw Error("replay");
~~~

This gives an infinite **synthetic backward** construction for one orientation. It does not give an infinite chain of overlapping shelves on consecutive primes, and it does not test whether the prime tape can realize the reflected example.
