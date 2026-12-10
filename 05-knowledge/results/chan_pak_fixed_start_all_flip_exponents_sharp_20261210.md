# All fixed-start multiflip spectrum exponents are sharp

For each attainable starting Hamilton path count $H$ and fixed $k\ge1$, the number of distinct positive gains at most $X$ from reversing at most $k$ arcs is
$$
 \Theta_{H,k}\big((\log X)^{2k-1}\big).
$$
The lower bound already holds for exactly $k$ flips from a transitive start, and with **no original paths lost**. Ordinally appending any fixed tournament of count $H$ proves the same lower bound for that $H$. The [strip-count upper bound](https://github.com/eliottcassidy2000/math/blob/d9569489a22139826798c2a7fe54c182e78d0f8a/05-knowledge/results/chan_pak_fixed_start_multiflip_sparse_spectrum_20261210.md) did not settle sharpness for $k\ge3$. The missing ingredient is separation of the positive integer monomials in the strip formula by linear forms in logarithms, and a spanning set of retained single and double intervals.

## 1. Use pairwise crossing seams

In the transitive order put the marked vertices in order
$$
 a_1,\ldots,a_k,b_1,\ldots,b_k
$$
and flip each $a_i\to b_i$. Denote the $2k-1$ intervening singleton gaps by $g_j\ge1$ in order, and write $I_i$ for the set of gap indices between $a_i,b_i$. The original ascending path is retained because every flipped endpoint pair has intervening vertices. All unmarked singleton lengths are unconstrained.

In the exact strip formula, for every core permutation and every subset of forced slots prohibited by inclusion–exclusion, the base at gap $j$ has the form
$$
 r_j=1+\sum_{i:j\in I_i}\delta_i,\qquad \delta_i\in\{-1,0,1\}.
$$
The signs encode, respectively, a prohibited forward slot along the flipped pair, no contribution, or a backward step along that pair. The same pair cannot contribute in both ways to one linear permutation: that would require the two endpoint vertices consecutive in both directions. Terms with some $r_j=0$ vanish for these positive gap lengths. Distinct vectors $\delta$ give distinct vectors $r$, since the first $k$ entries of $r-1$ are the prefix sums of $\delta$ (none of the $b_i$ has yet occurred). Thus a nonnegative $\delta$ can only come from the empty prohibitions subset; its contributions have positive sign.

In fact all $\delta\in\{0,1\}^k$ occur. For a nonempty set of selected pairs, put the unselected $a$ vertices first in increasing order, then the selected blocks $(b_i,a_i)$ in increasing $i$, and then the unselected $b$ vertices in increasing order. This core permutation uses exactly the selected backward steps. Every other direct step is a legal forward arc: at a junction between selected blocks the indices are different, and the unselected initial and terminal parts cannot complete a flipped pair across a junction. All gaps have at least one available slot. For the empty set the original order contributes, with no prohibition term of the same signed vector. In particular the following monomials occur with nonzero coefficients:
$$
 \begin{array}{ll}
 \text{single }i:& 2^{\sum_{j\in I_i}g_j},\\
 \text{adjacent pair }i,i+1:&
 2^{\sum_{j\in I_i\triangle I_{i+1}} g_j}
 3^{\sum_{j\in I_i\cap I_{i+1}} g_j}.
 \end{array}
$$
Here a coefficient counts contributing core permutations, and no cancellation can remove any of the displayed terms.

## 2. Separate the monomials of the *one integer* count

After grouping equal bases, the Hamilton path count has the finite exact form
$$
 F(g)=\sum_{r\in\mathcal R}c_r M_r(g),\qquad
 M_r(g)=\prod_j r_j^{g_j},\quad r_j\in\{1,\ldots,k+1\},\quad 0\ne c_r\in\mathbb Z.
$$
Let $\lambda_r=(\log r_j)_j$. Choose a strictly positive vector $v$ with all $\lambda_r\cdot v$ distinct, by avoiding finitely many hyperplanes. Choose a small fixed open box $B$ around $v$ in the positive orthant so that the intervals of values of $\lambda_r\cdot u$ for $u\in B$ are separated by some $\eta>0$. Order the finite list by these intervals. For all integer $g,g'\in N B$, each monomial of a lower band is at most $e^{-\eta N}$ times either of the values in the next higher band, even if it is evaluated at the other point.

For two unequal values of the **same** monomial at $g,g'$, their ratio is a product of powers of the fixed primes at most $k+1$, with exponents $O_k(N)$. By the [Baker–Matveev lower bound for linear forms in logarithms](https://doi.org/10.1070/IM2000v064n06ABEH000314), the absolute log ratio is bounded below by $N^{-A_k}$, up to a fixed positive factor, unless it is zero. It follows that the absolute difference is at least a factor $\gg_k N^{-A_k}$ times the larger monomial value (use $1-e^{-u}$ with $u$ the absolute log ratio). This also covers a single prime directly, and a constant monomial never has distinct values.

Suppose $F(g)=F(g')$ and consider the highest band in which the two monomial values differ. The contribution of that band, even allowing a signed $c_r$, exceeds the sum of the absolute lower-band differences for large $N$: a polynomial relative lower bound beats the exponential band separation. The higher bands cancel identically. This contradiction shows that equality of the one integer $F$ implies equality of **every** monomial value on $N B$. This argument does not claim arbitrary additive independence of prime powers; the separation of the bands is essential.

## 3. Read the individual lengths

Define $P_j=\sum_{t<j}g_t$ for the ordered $2k$ marks, so $P_1=0$. The valuation at two of single $i$ gives $D_i=P_{k+i}-P_i$. The valuation at three of the adjacent pair $i,i+1$ gives $E_i=P_{k+i}-P_{i+1}$. Consequently $g_i=D_i-E_i$ for $i<k$. These determine $P_1,\ldots,P_k$, and the $D_i$ give the remaining $P_{k+i}$. Thus the monomial values determine all $2k-1$ gap lengths. The box $NB$ has $\gg_k N^{2k-1}$ integer points and all its counts are at most $\exp(O_k(N))$. All gains are positive: the empty monomial gives the original path and at least one admissible nonempty backward subset gives new paths. Take $N$ a sufficiently small fixed multiple of $\log X$ to finish.

### Exact-size refinement

If the number $n$ of vertices is fixed as well, the number of gains at most $X$ is $\Theta_{H,k}(\min\{n,\log X\}^{2k-1})$ as $\min\{n,\log X\}\to\infty$. For the upper bound each relevant length is also at most $n$ in the strip argument. For the lower bound use $N$ a sufficiently small fixed multiple of $\min\{n,\log X\}$, and fill out to exactly $n$ vertices with unchanged ordinal singleton components outside the construction. These contribute factors of one to both counts. In particular, a single common size $O_{H,k}(\log X)$ suffices for the full lower exponent. The constants do not depend on $n$ or $X$, but do depend on the absolute starting count $H$; if the starting count grows with the board size, this theorem gives a different comparison.

**Finite control.** The integer coefficient computation below enumerates core permutations and prohibitions up to four flips. The numbers of nonzero base vectors are $2,4,9,22$, and every required single and adjacent pair is retained. This verifies the finite combinatorial model at these orders; the proof above supplies all orders and large gap lengths.

```js
function check(k){
 const n=2*k, spectrum=new Map(),match=(u,v)=>u>=0&&v>=0&&u<n&&v<n&&Math.abs(u-v)===k;
 function visit(w,unused){
  if(unused.length){for(const v of unused)visit([...w,v],unused.filter(x=>x!==v));return}
  const z=[-1,...w,n], b=Array(k).fill(0), blocked=[];
  for(let i=0;i<n+1;i++){const u=z[i],v=z[i+1];if(u>v){if(!match(u,v))return;b[v]=1}else if(match(u,v))blocked.push(u)}
  for(let t=0;t<1<<blocked.length;t++){
   const d=b.slice();let s=1;for(let j=0;j<blocked.length;j++)if(t>>j&1){d[blocked[j]]=-1;s=-s}
   const r=Array.from({length:n-1},(_,j)=>1+d.reduce((a,x,i)=>a+((i<=j&&j<i+k)?x:0),0));
   if(r.every(x=>x>0))spectrum.set(d.join(","),(spectrum.get(d.join(","))??0)+s);
  }
 }visit([],Array.from({length:n},(_,i)=>i));
 for(let i=0;i<k;i++){let d=Array(k).fill(0);d[i]=1;if(!(spectrum.get(d.join(","))>0))throw Error("single");if(i<k-1){d[i+1]=1;if(!(spectrum.get(d.join(","))>0))throw Error("pair");}}
 return [...spectrum.values()].filter(c=>c!==0).length;
}
for(let k=1;k<=4;k++)console.log(k,check(k));
```
