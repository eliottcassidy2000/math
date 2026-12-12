# Score-only recovery of the mixed-radix tournament return

For the equal-child triangle–tetrahedron words of the [marked return theorem](https://github.com/eliottcassidy2000/math/commit/766493c25d7d8ffc87b231cd8f19ed7ab057f2e3), neither signed adjacency nor a marked spectrum is needed to read the one-step disagreement. Write $N$ for the tournament order, $d(x)$ for its outdegree, and $D(k)$ for the number of disagreeing arcs after the marked address shift by $k$. Then
\[
 D(1)=4\operatorname{Var}_{x\text{ uniform}}d(x).
\]
Thus in this family the marked arc disagreement count is an **unmarked** statistic. The old [motif decoder](ramanujan_triangle_tetrahedron_fractal_carry_signature_20261211.md) already recovered the word from cyclic triangles; the new identity specifies exactly how that read and the marked one agree. The full *marked score* return also has an explicit formula.

## Degrees and the score histogram

Use the directed triangle as seed three and, for seed four, the cycle $0\to1\to2\to3\to0$ with diagonals $0\to2,3\to1$. The respective seed score lists are $(1,1,1)$ and $(2,1,1,2)$. If a block of child size $n$ occupies macro position $u$, the score of its vertex at child address $y$ is $n d_{\rm seed}(u)+d_H(y)$. The macro digits of a uniform vertex are independent. After centering at $(N-1)/2$, each three contributes zero, while each four contributes an independent fair $\pm n/2$ where $n$ is its suffix order. Consequently
\[
 \operatorname{Var}(d)=\frac14\sum_{\text{four digits}} n^2 .
\]
The last sum is exactly the marked one-step disagreement from the return theorem. Since successive suffix orders at fours decrease by a factor of at least four, the score histogram has $2^{\#4}$ distinct values, each occurring $N/2^{\#4}$ times: a sign discrepancy at the largest differing suffix cannot be canceled by all smaller suffixes. The score-variance identity and the previously proved marked-count decoder now give a direct unmarked score decoder. In motif terms, if $C_3$ is the cyclic triangle count,
\[
 D(1)=\frac{N^2-1}{3}-\frac{8C_3}{N},
\]
by counting each transitive triangle at its unique top vertex via $\sum_x\binom{d(x)}2$.

There is also an exact resolution scale: among words at a fixed $N=3^a4^b$ with $a,b\ge1$, the minimum nonzero difference in $D(1)$ is **8**. Every earlier four has suffix square divisible by 16, while the last four's suffix square is a power of nine, hence $D(1)\equiv1\pmod8$. The values are distinct by the decoder, and words with the same prefix and terminal $34$ versus $43$ attain gap eight. Equivalently the minimum difference in degree variance is 2 or in cyclic triangle count is $N$.

## Full score energy under the marked address shift

Set $H(k)=\sum_x[d(x)-d(x+k)]^2$, with indices read cyclically. At an outer radix $b$ write $k=bq+r$ with $0\le r<b$ and child order $n$. The cross term between seed and child score differences cancels exactly: within any given macro slot the child is shifted by $q$ or $q+1$, and such a permutation has score difference of mean zero. Thus
\[
 H(k)=n^3 h_b(r)+(b-r)H_{\rm child}(q)+rH_{\rm child}(q+1),
\]
where $h_b$ is the same seed score return. Directly $h_3=0$ and $h_4=(0,2,4,2)$. The same interpolation as the marked arc profile now yields
\[
 H(k)=2\sum_{\text{four digits}} n^3\operatorname{dist}(k,L\mathbb Z),
 \qquad L=N/n.
\]
The periods and disjoint Fourier bands are the same, but the weights carry one additional factor of child size. At shift one there is even a signed pointwise read: each four contributes exactly $n$ vertices at score displacement $+n$ and $n$ at $-n$, in disjoint macro slots; only the wrap slot recurses. Therefore one does not need to compare any individual edges to recover $D(1)$.

This does not say degree lists determine arbitrary tournaments or arbitrary marked transports. A finite synchronized Frobenius cycle still does not give the bundle and meromorphic Frobenius map of a [shtuka](https://people.mpim-bonn.mpg.de/scholze/Berkeley.pdf#page=10).

## Exact replay

The script computes degrees directly from all arcs in 31 words and tests every one of their 2,801 shifts.

~~~js
const words=[[]];
for(let d=0;d<4;d++)for(const w of words.filter(v=>v.length===d))words.push([...w,3],[...w,4]);
let vertices=0,powers=0,degreeChecks=0;
const seed={3:[[0,1,0],[0,0,1],[1,0,0]],4:[[0,1,1,0],[0,0,1,0],[0,0,0,1],[1,1,0,0]]};
for(const w of words){
 const N=w.reduce((p,b)=>p*b,1);
 const edge=(x,y)=>{for(const b of w){if(x%b!==y%b)return seed[b][x%b][y%b];x=Math.floor(x/b);y=Math.floor(y/b);}return 0;};
 const d=Array.from({length:N},(_,x)=>Array.from({length:N},(_,y)=>edge(x,y)).reduce((a,b)=>a+b,0));
 const marks=[];let P=1;for(const b of w){P*=b;if(b===4)marks.push([P,N/P]);}
 const varCount=d.reduce((s,x)=>s+(2*x-N+1)**2,0);
 if(varCount!==N*marks.reduce((s,[,n])=>s+n*n,0))throw Error("variance");
 const freq=new Map();for(let x=0;x<N;x++){const h=d[x]-d[(x+1)%N];freq.set(h,(freq.get(h)??0)+1);}
 for(const [,n] of marks)if(freq.get(n)!==n||freq.get(-n)!==n)throw Error("signed histogram");
 if(freq.size!==2*marks.length+1)throw Error("extra score defect");
 for(let k=0;k<N;k++){
  const actual=d.reduce((s,x,j)=>s+(x-d[(j+k)%N])**2,0);
  const pred=2*marks.reduce((s,[L,n])=>s+n**3*Math.min(k%L,L-k%L),0);
  if(actual!==pred)throw Error("score energy");powers++;
 }
 vertices+=N;degreeChecks+=N*N;
}
return {words:words.length,vertices,powers,degreeChecks};
~~~
