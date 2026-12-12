# Hamilton path bias on coherent sparse supports: an even-run transfer matrix

2026-12-12 · Riemann · **Proved.** The [local cut/curl saddle](https://github.com/eliottcassidy2000/math/commit/5f06581d9d2a2f9db0052b5e0a94e1f86198f0e5) distinguishes gradient from circulation to second order. For a disjoint union of coherently directed paths and cycles there is a global law, including an exact three-state matrix. In a cycle cover the quadratic coefficient cannot see the cycle lengths, but the quartic coefficient reads the number of triangle vertices exactly.

## Even runs

Independently orient each edge of a tournament on \(n\) vertices. On prescribed directed support edges \(e\), give the prescribed direction probability \((1+t a_e)/2\), where \(a_e>0\) and \(0\le t\le1/\max a_e\); all other edges are fair. The support is a union of vertex-disjoint directed paths and coherently directed cycles. Write \(H\) for the number of ordered directed Hamilton paths, and \((n)_k=n!/(n-k)!\). Then
\[
\frac{\mathbb E H}{n!/2^{n-1}}
= \sum_{S}
  \frac{2^{c(S)}}{(n)_{|S|}}\,t^{|S|}
  \prod_{e\in S} a_e.
\]
Here \(S\) ranges over subsets of support edges whose nonempty components are paths of even edge length, \(c(S)\) is their number, and selecting an entire support cycle is forbidden. Isolated vertices do not count as components. This polynomial is globally increasing when at least one pair of adjacent support edges is present, and constant otherwise. Increasing means strictly increasing between distinct nonnegative amplitude values in the allowed interval.

To prove the identity, average over vertex orders and expand a path's probability after dividing out \(2^{1-n}\). A chosen subset of path edges can be grouped by its unordered support set \(S\). It cannot contain a cycle. A component must appear as one consecutive block in the order, with either traversal orientation. Reversing that block multiplies its factor by \((-1)^\ell\) for a component of length \(\ell\); this gives exact cancellation for odd components. In an even component both choices give \(+\prod a_e\) by coherence. Collapsing each component to a block leaves \((n-|S|)!\) orders, and even components each have two orientations. The result follows. Both argument and formula concern linear probability bias; with a uniform log-odds parameter on the support substitute \(t=\tanh(\theta/2)\). The result is not global monotonicity for general dense circulation.

## The transfer matrix and two cycle-length reads

In unit amplitude, collect the numerators in a polynomial \(Z(z)\) before dividing the degree-\(k\) coefficient by \((n)_k\). The polynomial \(Z\) factors over support components. Read around a cycle with states 0, 1, 2 for no run, odd run, or positive even run:
\[
M(z)=\begin{pmatrix}1&2z&0\\0&0&z\\1&z&0\end{pmatrix},
\qquad
Z_m(z)=\operatorname{tr} M(z)^m-2\mathbf1_{2\mid m} z^m.
\]
The transition \(0\to1\) starts a selected run and pays its two block orientations. A nonempty run may end only from state 2. A circular selection with a zero has a unique valid state path if its runs are even, and none otherwise. With no zero there are two alternating state paths for even \(m\), both inadmissible since a Hamilton path cannot contain the entire support cycle. This explains the exact correction. A directed path instead starts in state 0 and ends in state 0 or 2.

For a cycle cover with \(n\ge5\), let \(v_3\) count vertices in support triangles. The quadratic numerator is \(2n\), and the quartic numerator is
\[
[z^4]Z(z)=4\left[\binom n2-n\right]-2(n-v_3)=2n^2-8n+2v_3.
\]
Indeed there are \(n\) two-edge wedges. Of the unordered wedge pairs, \(n\) overlap in an edge, since every support edge belongs to exactly two wedges and those two wedges share only that edge. Every remaining pair would contribute 4 if disconnected. On each cycle of length at least five, adjacent nonoverlapping wedge pairs instead merge into a four-edge run, reducing 4 to 2; there are as many such pairs as vertices on that cycle. On a four-cycle the two disjoint wedge pairs both make the forbidden full cycle and each must be removed entirely. Triangles have no disjoint wedges on their own component. This proves the formula.

For equal-size comparisons on eight labels:
\[
\begin{array}{c|l}
\text{support}& Z(z)\\\hline
C_3\sqcup C_5&1+16z^2+70z^4+60z^6\\
C_8 & 1+16z^2+64z^4+48z^6\\
C_4\sqcup C_4 & 1+16z^2+64z^4.
\end{array}
\]
The \(3+5\) partition first separates in order four, while the latter two only separate at order six. These are independent tournament models in an identical size, all with expected balanced scores, not assertions about the ordinary unlabeled tournament census. The traces are local finite matrices; no across-prime compatibility is claimed.

## Three archive prompts

- [Tournament tiling score partition function](https://github.com/eliottcassidy2000/math/commit/d07998d52ad9f9c621a436e6a7f1f9a96278a8da): keep the generating polynomial before the final statistic is applied. Here the factorial division is the linear step after multiplying the components.
- [Triangular-lattice honeycomb face deficit](https://github.com/eliottcassidy2000/math/commit/55166e6157e383ff004051a051edf4e4dd6f3d2b): count the missing local configurations instead of bounding only the whole shape. Here merged wedges and closed cycles give different corrections.
- [Projective vs. affine Frobenius clocks](https://github.com/eliottcassidy2000/math/commit/3991bfbf9733a92d2af4116e5702d47cbd22647f): compare what is fixed in a matrix read with the smaller collection of admissible marked objects. Here the closed all-selected trace terms are inadmissible for Hamilton paths, so the correction is explicit.

## Exact replay

The replay matches the even-run formula to the direct permutation expectation on nine path/cycle supports, at amplitudes \(0,1/2,1\); it uses integer arithmetic at these sizes.

```js
function runs(bits, cycle) {
  let a=bits.slice();
  if(cycle){
    const p=a.indexOf(0);
    if(p<0)return null;
    a=a.slice(p+1).concat(a.slice(0,p+1));
  }else a.push(0);
  let r=0,b=0;
  for(const x of a) {if(x)b++;else if(b){if(b%2)return null;r++;b=0}}
  return r;
}
function fact(n){let a=1;while(n)a*=n--;return a}
function check(spec) {
  let n=0;const edges=[],groups=[];
  for(const [m,c] of spec){
    groups.push([edges.length,c?m:m-1,c]);
    for(let j=0;j<m-1;j++)edges.push([n+j,n+j+1]);
    if(c)edges.push([n+m-1,n]);
    n+=m;
  }
  const coeff=Array(n).fill(0);
  for(let mask=0;mask<1<<edges.length;mask++){
    let r=0,k=0;
    for(const [start,len,c] of groups){
      const a=Array.from({length:len},(_,i)=>mask>>(start+i)&1);
      const rc=runs(a,c);if(rc===null){r=-1;break}r+=rc;k+=a.reduce((x,y)=>x+y,0);
    }
    if(r>=0)coeff[k]+=2**r;
  }
  const S=Array.from({length:n},()=>Array(n).fill(0));
  for(const [i,j] of edges){S[i][j]=1;S[j][i]=-1}
  for(const a of [0,1,2]){
    let sum=0;
    function dfs(mask,last,prod){
      if(mask===(1<<n)-1){sum+=prod;return}
      for(let i=0;i<n;i++)if(!(mask>>i&1))dfs(mask|1<<i,i,prod*(last<0?1:(2+a*S[last][i])));
    }
    dfs(0,-1,1);
    const p=coeff.reduce((s,c,k)=>s+c*fact(n-k)*a**k*2**(n-1-k),0);
    if(sum!==p)throw Error([spec,a,sum,p]);
  }
  return coeff;
}
const C=m=>[m,true], P=m=>[m,false];
const specs=[[C(3)],[C(5)],[C(8)],[C(3),C(5)],[C(4),C(4)],[P(3),C(4),P(1)],[P(8)],[C(6),P(2)],[C(3),C(3),P(2)]];
for(const spec of specs)console.log(JSON.stringify(spec),check(spec));
```
