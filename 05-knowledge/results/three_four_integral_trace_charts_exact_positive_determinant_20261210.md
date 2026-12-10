# Exact positive trace determinant costs on three and four integral charts
December 10, 2026. This uses the same global balanced trace as the [scaled cyclotomic positivity obstruction](https://github.com/eliottcassidy2000/math/blob/65121aa5a0ab726df7d5bc292cd36e40d48789ac/05-knowledge/results/scaled_cyclotomic_positive_balanced_trace_determinant_gap_20261210.md), but computes a minimum, not just a lower bound.

For three distinct integral nodes \(\alpha<\beta<\gamma\), put \(s=\beta-\alpha,\ t=\gamma-\beta\). On the power-basis order with those roots, the exact minimum determinant among positive definite integral symmetric forms with multiplication by \(x\) self-adjoint is \(\max(1,st-1)\). For \(st\ge2\) the unique attaining twist is \(g=1+(x-\alpha)(x-\gamma)\). For the four-node board \(0,2,4,6\), the exact minimum is 65.

## A shared leading-coefficient budget

For any distinct integral nodes \(\alpha_0<\cdots<\alpha_d\) and their monic polynomial \(G\), let \(\lambda(u)=[x^d](u\bmod G)\). The pairing \(\lambda(uv)\) is unimodular, by a unit anti-triangular Gram matrix. Balance identifies any integral symmetric form uniquely with \(\lambda(guv)\) for an integral twist \(g\), since its value on \((u,v)\) is its functional on \(uv\). Over the roots its weights are \(g(\alpha_i)/G'(\alpha_i)\); positivity requires all of these to be positive, by diagonalizing over \(\mathbb R\). Writing \(a_i=|g(\alpha_i)|\ge1,\ w_i=1/|G'(\alpha_i)|\), its determinant is \(\prod_i a_i\), by unimodularity of the untwisted pairing. Also the leading coefficient of \(g\) is the positive integer \(\sum_i w_i a_i\) by interpolation. Hence
\[
 \det\ge 1+\sum_i(a_i-1)\ge 1+\frac{1-\sum_i w_i}{\max_i w_i}.
\]
For \(d+1\) equally spaced charts of spacing \(s\), this reads \(1+(s^d d!-2^d)/\binom d{\lfloor d/2\rfloor}\), then take the ceiling and max with 1.

For three nodes the weights sum to \(2/(st)\), and their unique maximum is the middle weight \(1/(st)\). Thus equality for \(st\ge2\) forces the outside magnitudes to be 1, and the middle one to be \(st-1\). The stated polynomial realizes these signs and magnitudes; if \(st=1\), instead take \(1+2(x-\alpha)(x-\gamma)\) for magnitudes \(1,1,1\). On the symmetric three-chart board \((-s,0,s)\), \(s\ge2\), the minimizing Gram matrix in the power basis is \(\bigl(\begin{smallmatrix}1&0&1\\0&1&0\\1&0&s^2\end{smallmatrix}\bigr)\); replacing \(x^2\) by \(x^2-1\) makes the single positive cost \(s^2-1\) explicit.

## Four charts: divisibility beyond the leading-coefficient test

At \(0,2,4,6\) write the alternating values as \((-a,b,-c,d)\), with all magnitudes positive integers. An integral interpolant exists exactly when its Newton coefficients in the monic basis \(1,x,x(x-2),x(x-2)(x-4)\) are integers. These conditions are
\[
 2\mid a+b,\qquad 8\mid a+2b+c,\qquad 48\mid a+3b+3c+d.
\]
The tuple \((1,1,13,5)\) satisfies these and has determinant 65. The exact check for any competing tuple with determinant at most 65 is now tiny: each of \(a,b,c\) is at most 65 and \(d\) can be taken as the least positive representative of its required residue modulo 48. For a fixed triple the larger representatives strictly increase the determinant. The loop gives only \((1,1,13,5)\) and its reflected tuple \((5,13,1,1)\) at the minimum and none below:
~~~js
let best=65, hits=[];
for(let a=1;a<=65;a++)for(let b=1;b<=65;b++)for(let c=1;c<=65;c++){
  if((a+b)%2 || (a+2*b+c)%8) continue;
  const d=48-(a+3*b+3*c)%48, N=a*b*c*d;
  if(N<best){best=N;hits=[];}
  if(N===best) hits.push([a,b,c,d]);
}
if(best!==65 || hits.join(";")!=="1,1,13,5;5,13,1,1") throw Error("determinant");
~~~
The leading-coefficient estimate alone only yields 15 on this board. The gap to 65 is caused by the lower-order Newton divisibilities, which are part of the same fixed integral lattice.
