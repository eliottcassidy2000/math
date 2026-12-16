# The entire odd-carrier staircase of the donor circle

Consider the additive donor equations \(z_v-z_u\bmod q\in\{0,\ldots,m\}\) on a full tournament, with \(q>2m\). This is the reduction of \(z_v=B(z_u+\epsilon_{uv})\) whenever \(B\equiv1\bmod q\). The [explicit three-to-five boundary](https://github.com/eliottcassidy2000/math/blob/8d53abe3aeea43f0386065237d78a9dab94e6fc2/research/bombieri-lang-donor-clock-exact-three-to-five-boundary.md) extends to a complete staircase.

**Exact carrier theorem.** Every phase chart either unfolds into an interval of length \(m\), or has a unique partition into \(k=2r+1\ge3\) nonempty cyclically ordered shores. Between shores the tournament is the regular carousel \(C_k\): shore \(i\) beats the next \(r\) shores and loses to the previous \(r\). The exact existence threshold for this carrier is
\[
r(q-2m)\le m.
\]
At equality the \(k\) occupied phases are exactly equally spaced, one per shore. Hence the entry ratios are \(3,\;5/2,\;7/3,\;9/4,\ldots\). For a fixed carousel blow-up, put \(C=\sum_{i=0}^{k-1} c_i\) where \(c_i\) counts the strongly connected components inside shore \(i\). Its exact number of wrapped labelings is
\[
\binom{km-rq+C-1}{C-1}
\]
when \(km-rq\ge0\), and zero otherwise. Normalized labels are counted, rather than the \(q\) common scalar translates. This exhausts all charts throughout \(q>2m\); it does not assert that a pooled read on a circle is a physical comparison in Collatz.

## Antipodal runs force oddness

First collapse equal phases, keeping the named vertices in their fibers. On the additive circle put a shadow at the antipode of each occupied phase; a phase is never a shadow since opposite phases cannot be compared with width \(m<q/2\). List phases and shadows in cyclic order and group maximal successive runs of one type. Suppose there are \(k\) phase runs, hence also \(k\) shadow runs. The antipodal map preserves cyclic order, exchanges the two run types, and acts on the \(2k\) runs by a nontrivial rotation of order two. It must shift by exactly \(k\) positions. Exchanging the alternating types forces \(k\) to be odd.

If \(k=1\), the phases lie within a semicircle, hence their first and last phases differ by at most \(m\). If \(k=2r+1\), take a phase in run \(i\). Its antipode lies in the shadow run between phase runs \(i+r\) and \(i+r+1\). Thus every phase in \(i\) sees the next \(r\) runs clockwise before its antipode, making exactly those out-neighbors. All comparisons of different phases inside a run point forward. The full chart is a blow-up of the asserted quotient.

The partition is intrinsic to the tournament whenever \(k\ge3\). The carousel has no proper nonsingleton module: rotate a pair in a module to \(0,d\), \(1\le d\le r\). Vertex \(r+1\) distinguishes them and must join the module. Then \(0,r+1\) together distinguish every other vertex. In a blow-up, a proper module meeting multiple shores would project to a nonsingleton module or to all shores; the latter is impossible because any excluded vertex has both an in-shore direction and an out-shore direction among the other shores. Hence the shores are the maximal proper modules. The successor is also intrinsic: among the \(r\) out-neighbor shores the orientation is transitive, and the first is the unique source. Thus there is no unidentified multiplicity from cyclic order or reflection.

## Exact gap inverse and count

Choose the left phase \(a_i\) of each shore, let its internal width be \(w_i\), and let \(h_i=a_{i+1}-a_i\) clockwise, so \(\sum h_i=q\). For each shore the furthest forward target must still be at distance at most \(m\), giving
\[
 S_i=\sum_{j=0}^{r-1}h_{i+j}=m-w_{i+r}-d_i,\qquad d_i\ge0.
\]
Therefore \(\sum_iw_i+\sum_id_i=km-rq\). Conversely, given these nonnegative widths and slacks, the complementary two \(r\)-windows omit just one gap, so
\[
 h_i=q-S_{i+1}-S_{i+r+1}
     =q-2m+w_i+w_{i+r+1}+d_{i+1}+d_{i+r+1}.
\]
This is integral and \(h_i>w_i\) since \(q>2m\). Its \(r\)-windows have the prescribed values, because summing the inverse over a window gives \(rq-\sum_{j\ne i}S_j=S_i\). All shorter forward arcs are then legal, and the reverse orientations follow from the carousel. Thus the inverse realizes every width/slack tuple. At equality all widths and slacks vanish and all gaps are \(q-2m=q/k\).

Inside shore \(i\) every SCC is at one level and its \(c_i-1\) ordered gaps are arbitrary nonnegative integers totaling \(w_i\). Across shores we have \(k\) slacks. There are \(C\) nonnegative variables with sum \(km-rq\); each determines a unique labeling since the complete labeled differences determine the chart up to one translation. This proves the exact count. In the unwrapped sector the ordinary ordered SCC count \(\binom{m+c-1}{c-1}\) still holds, including the constant labeling on a strongly connected board.

## Every prime-power entrance carrier loses one digit

Suppose \(q=p^h\) and \(r q=km\) at a nontrivial entrance. Because \(\gcd(r,k)=1\), the odd integer \(k\) divides \(q\), so \(k=p^u\). Its equally spaced one-step circuit has digit \(s=q/k\) on each edge. If \(B\equiv1\bmod q\), a putative lift one digit further would satisfy
\[
 (1-B^k)z=B(1+B+\cdots+B^{k-1})s\pmod{p^{h+1}}.
\]
The geometric sum has valuation \(u\) by the odd-prime lifting identity, so the right side has valuation exactly \(h\); the left has valuation at least \(h+u\). No lift exists. This concerns each entrance label itself, not the lifted behavior of interior charts with positive slack. In particular the seven-phase entrance at \(q/m=7/3\) dies, while the independent seven-clock example in the [three-shore sector](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d6a27fc7f523cceb1e62d1d2f6615b406105ce27/sources/bombieri-lang-seven-clock-wrapped-donor-arbitrary-depth-source-gate.md) can lift: the nominal modulus and alphabet width alone do not pin the carrier.

## Finite specialized replay

This tests full normalized phase assignments on several frozen blow-ups of carousels of orders three, five, seven and nine. It does not assume the run description in its counting loop.

```js

function choose(n,k){let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return Math.round(x);}
function boardSizes(parts,m,q){
 const C=parts.reduce((a,b)=>a+b,0),k=parts.length,r=(k-1)/2;
 const shore=parts.flatMap((s,i)=>Array(s).fill(i));
 const x=Array(C).fill(0),M=t=>(t%q+q)%q;
 const arrow=(i,j)=>shore[i]===shore[j]?i<j:((shore[j]-shore[i]+k)%k<=r);
 let count=0;
 function go(i){if(i===C){count++;return;}
  for(let t=0;t<=m;t++){
   x[i]=M(arrow(0,i)?t:-t);
   if(Array.from({length:i},(_,j)=>j).every(j=>M(arrow(j,i)?x[i]-x[j]:x[j]-x[i])<=m))go(i+1);
  }
 }
 go(1);
 const D=k*m-r*q,expected=D<0?1:1+choose(D+C-1,C-1);
 if(count!==expected)throw Error(JSON.stringify({parts,m,q,count,expected}));
 return count;
}
const checked=[
 [[1,2,1],3,8],[[2,2,1],4,10],[[1,1,1,1,1],2,5],[[1,1,2,1,1],4,9],
 [[1,1,1,1,1],4,11],[[1,1,1,1,1,1,1],3,7],[[1,1,1,1,1,1,1],4,9],
 [[1,1,1,1,1,1,1],7,15],[[1,1,1,1,1,1,1,1,1],4,9]
].map(([a,m,q])=>boardSizes(a,m,q));

if(checked.join()!=='5,16,2,22,1,2,8,211,2')throw Error('finite replay');
```
