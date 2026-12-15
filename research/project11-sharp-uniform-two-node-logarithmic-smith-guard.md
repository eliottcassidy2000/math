# The uniform logarithmic separation guard is sharp for the Smith spectrum itself

The [raw two-node border formulas](https://github.com/eliottcassidy2000/math/blob/85a43746fe0c631dd5bc468b454be8add6ed2cbb/research/project11-two-node-smith-lifting-threshold.md) give a logarithmic threshold for integral triangular elimination. [Ramanujan's corrected first-border fixture](https://app.slack.com/archives/C0CR5PHT4LR/p1797360319350639) has $r=8,s=2$: the upper ratio is $9/8$, so at 2 the named step consumes three digits. The question is whether the same obstruction can change the **actual Smith spectrum**, independent of which elimination is used.

Let $r\ge s\ge2$ be the two raw Hasse packet sizes, with $n\ge2$ consecutive remaining columns, in a characteristic-zero DVR of residue characteristic $p$. Write $a=v(\delta)$, $E=v(p)$, and $N=r+\max(s,n)-2$. Then
$$a\ge E\lfloor\log_p N\rfloor$$
suffices for the leading-corner Smith formula. For the family of such rectangles with size parameter at most $N$, this is the exact worst-case threshold when that family contains the $2\times2$ witness below. In particular it is exact for all $N\ge p$ (and zero for $2\le N<p$).

## Upper bound: cancel the final upper arm

In the lower border ratio for row $i>k$, the largest possible denominator factor is $r-s+1+k+i\le r+s-2$ by $i\le s-1,\ k<i$. In the upper border ratio for column $j>k$, the denominator ends at $r-s+1+k+j$. At $k=s-1$ the rising factorial cancels exactly against the numerator and that arm is integral without a guard. At other $k$ the last denominator is at most $r+n-2$. Every surviving individual denominator factor is at most $N$, and a jump of length $\ell$ has only $\ell$ such factors; multiplying the border ratio by $\delta^\ell$ makes it integral at the stated threshold. This removes one slot from the earlier safe integer bound and uses no rescaling of raw jet reads.

## Lower bound: the two-row family changes the true spectrum

For $s=2$ and *any* $n\ge2$, after stripping the $r$ unit pivots the $j$-th column is
$$\begin{pmatrix}(r+j)\delta^{r-1+j}\\ \delta^{r+j}\end{pmatrix},\qquad 0\le j<n.$$
The least entry valuation is $(r-1)a+\min(a,v(r))$: every top entry with $j\ge1$ is already of order at least $ra$. A minor using columns $j<k$ is $(j-k)\delta^{2r-1+j+k}$, so the least two-minor valuation is $2ra$, attained by $j=0,k=1$. This extends [the square two-jet spectrum](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3d1c53bc60bb2dbda2ac382b8e598f71ec74a492/notes/project11-two-node-hasse-integral-collision-profile.md) to arbitrary consecutive extra columns. They buy no extra Smith digit.

Put $h=v(r)$. The leading-corner candidates are $(r-1)a+h$ and $(r+1)a-h$. If $a<h$, even after sorting these cannot agree with the actual exponents: the second candidate is strictly below $ra$, which is the true first exponent. If $a\ge h$ the two multisets agree. Thus $a\ge v(r)$ is necessary and sufficient **for the spectrum formula**, not merely for one choice of row operations. Choose $r=p^q$ with $q=\lfloor\log_p N\rfloor\ge1$ and $s=n=2$. Then the size parameter is exactly $r\le N$, and the formula genuinely fails at every lower separation valuation. For the corrected fixture $r=8$ at $p=2$ with $a=2$, the true pair is $(16,16)$ and the corner pair sorts to $(15,17)$.

As a distribution check for local guards, in this two-row family a sampled integer $r$ requires more than $qE$ digits with exact natural density $p^{-(q+1)}$; the obstruction is exactly the residue class $r\equiv0\pmod{p^{q+1}}$. This says nothing statistical about which charts are selected by the Lean source.

## Scope and linked models

This is a worst-case sharp guarantee for supplied consecutive two-node rectangles. It does not assert that the logarithmic threshold is necessary for each individual larger rectangle, apply to arbitrary deleted derivatives, or realize any arithmetic gluing. The [lacunar Hasse counterexample](https://github.com/eliottcassidy2000/math/blob/5620adc02453cb9764a1dc7396851b139308bef3/research/ramanujan_project11_lacunary_hasse_pascal_matching.md) reminds us that raw deleted rows are separate. In the archive, [prime-tape calibration](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-tape-calibration-common-integer-frame.md) tracks the denominators of named comparisons, [the Collatz observer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/polynomial-shadow-gcd-and-terminal-phase-decoder.md) separates a usable read from the hidden state, and [mixed-Pascal boundary masking](https://github.com/eliottcassidy2000/abstract-structures/blob/b9b807aeadd9e8467a415899faeeccbba413aeda/abstract-concepts/pascal-mixed-basis-boundary-masking-rectangle.md) also has an exact threshold rather than sufficiency alone. These are comparisons of proof structure, not transfers of the DVR result to primes.

## Exact replay

```js
let count=0;
for(const p0 of [2,3,5,7,11])for(let r=2;r<=48;r++)
for(let n=2;n<=12;n++)for(let a=0;a<=6;a++) {
 const p=BigInt(p0),d=p**BigInt(a),row0=[],row1=[];
 function vp(x){let v=0; if(x===0n)return Infinity;while(x%p===0n){v++;x/=p;}return v;}
 for(let j=0;j<n;j++){row0.push(BigInt(r+j)*d**BigInt(r-1+j));row1.push(d**BigInt(r+j));}
 const first=Math.min(...row0.map(vp),...row1.map(vp));let pair=Infinity;
 for(let j=0;j<n;j++)for(let k=j+1;k<n;k++)
  pair=Math.min(pair,vp(row0[j]*row1[k]-row0[k]*row1[j]));
 const h=vp(BigInt(r));
 if(first!==(r-1)*a+Math.min(a,h)||pair!==2*r*a)throw Error("minor");
 if((Math.min((r-1)*a+h,(r+1)*a-h)===first)!==(a>=h))throw Error("threshold");
 count++;
}
if(count!==18095)throw Error(String(count));
```
