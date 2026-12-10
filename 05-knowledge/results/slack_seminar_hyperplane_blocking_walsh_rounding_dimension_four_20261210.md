# Exact weighted hyperplane rounding on 16 labels, and a 13-site two-axis blocker

[Euler's 22-site theorem and higher-axis recurrence](slack_seminar_plane_box_blocking_higher_axis_floor_20261210.md) use integer Walsh constraints on eight-site margins. In affine dimension four the rounded single-axis bound is also exact, and the resulting two-axis lower bound is attained by a punctured inverse graph rather than the cube graph.

## Exact one-axis budget

For nonnegative integer weights on the \(16\) sites of \(\mathbb F_2^4\), require weight at least \(b\) in each affine hyperplane. Write \(b=8q+r\), \(0\le r<8\). The exact minimum total is \(16q+M_r\), where
\[
\begin{array}{c|rrrrrrrr}
r&0&1&2&3&4&5&6&7\\\hline
M_r&0&5&6&9&10&13&14&15.
\end{array}
\]
In particular, the exact two-axis blocker size for \(16\times16\) is 13, and for \(k\) such axes the blocker must have at least \(2^{k+2}-3\) sites. Only the one- and two-axis bounds are asserted tight here.

Proof of the table. Let the total be \(16q+t\) and subtract \(q\) from every site weight, obtaining signed integers \(u_x\). All nonconstant Walsh coefficients have magnitude at most \(t-2r\), as each complementary half has weight at least \(b\). Consequently
\[
16t\ \le\ 16\sum_x u_x^2
=\ t^2+\sum_{\xi\ne0}\widehat u(\xi)^2
\ \le\ t^2+15(t-2r)^2.
\]
For \(r=2,3,4,6,7\), respectively, \(t=5,8,9,13,14\) fails this inequality. For \(r=1,t=4\) and \(r=5,t=12\), the upper bound gives \(\sum u_x^2<t+1\). Equality \(\sum u_x^2=t\) follows, so all \(u_x\) are \(0\) or \(1\), even though negative offsets were initially allowed. Four sites cannot affinely span dimension four, so the first candidate misses a hyperplane; in the second candidate the complement of four sites fits in a hyperplane and leaves only four selected sites in that half. Smaller totals are excluded by monotonicity under adding weights.

For the matching upper bounds, start with uniform weight \(q\). At \(r=1\) add an affine basis of five sites. At \(r=2\) add the six sites \(0,e_1,e_2,e_3,e_4,e_1+e_2+e_3+e_4\). They span and XOR to zero, so each half sees a positive even count. At \(r=4\), the ten zero sites of the bent quadratic \(x_1x_2+x_3x_4\) have four or six in each half; remove one for \(r=3\). At \(r=5,6,7\) add every site except three, two, or one sites respectively. The \(r=0\) case is uniform.

For the iterated bound, restriction of a \(k\)-axis blocker to any half of an axis must project to a \((k-1)\)-axis blocker in the other axes. Projection can only decrease the count, so the table applies to those slice weights. Begin with \(M_1=5\) for one axis; the residue \(5\bmod8\) recurs because \(2(8q+5)+3=16q+13\).

## The sharp \(16\times16\) construction

Use polynomial labels in \(\mathbb F_{16}\) with modulus \(X^4+X+1\). Take the inverse graph \(y=x^{-1}\) with \(0^{-1}=0\), and delete the three sites with \(x=0,1,2\). The following exact 900-box replay verifies that each pair of affine hyperplanes still meets the 13 retained sites. A matching lower bound follows from the table at \(b=5\): each first-axis hyperplane needs at least five sites to project to an affine-spanning set in the second factor.

~~~js
const inverse=[0,1,9,14,13,11,7,6,15,2,12,5,10,4,3,8];
const par=x=>{x^=x>>>2;x^=x>>>1;return x&1};
let hist=Array(9).fill(0);
for(let a=1;a<16;a++)for(let b=1;b<16;b++){
  const counts=[0,0,0,0];
  for(let x=3;x<16;x++)counts[2*par(a&x)+par(b&inverse[x])]++;
  for(const k of counts){if(!k)throw Error("missed box");hist[k]++;}
}
console.log(hist);
~~~

## An exact bent residue in every even affine dimension

The same Parseval bound identifies a particularly rigid residue on \(N=2^s\) sites for **even** \(s\). For the demand \(b=qN/2+N/4\), the minimum total is exactly
\[
qN+N/2+\sqrt N/2.
\]
Indeed \(t=N/2+\delta\), with every nonconstant coefficient at most \(\delta\), gives \(Nt\le t^2+(N-1)\delta^2\), or \(\delta^2\ge N/4\). At equality all offsets are \(0\) or \(1\), and all nonconstant Walsh magnitudes equal \(\sqrt N/2\). The large half of a nondegenerate bent quadratic attains it. Thus this rounded budget forces a difference-set spectrum, not just a low-variance one.
