# Three marked staircase margins can force a nearly linear simultaneous flip

2026-12-11. **Proved.** For every sufficiently large order \(N\), there is a three-margin fiber of binary tournament staircase boards with exactly two boards and labelled Hamming distance \(N^{1-o(1)}\) or larger. In particular the size of a legal move bank cannot be bounded independently of order, and even allowing every simultaneous reversal on at most \(N^\alpha\) arcs for any fixed \(\alpha<1\) does not connect all fibers. A concrete subsequence has
\[
 N=(2d-1)^d+2,\qquad\text{indispensable reversal size }2d!,\quad d\ge3.
\]
This strengthens [Littlewood's order-seven two-board fiber](https://github.com/eliottcassidy2000/math/commit/9e55e3965be187c6991a94b2daa81873671ce3b3). The claims concern a fixed marked Hamilton spine and preservation of all three margins at every intermediate board, not connectivity of the unconstrained or unmarked metagraph.

## 1. An exposed cycle from local pair-sum uniqueness

For each \(N\), use Littlewood's staircase coordinates \(i,j\ge0,\ i+j\le N-3\) for off-spine arcs \((i,i+j+2)\). Fix row, range-column, and diagonal sums. Suppose \(c_1,\ldots,c_r\) are distinct nonnegative integers in cyclic order, \(r\ge3\), and each neighbor sum \(c_i+c_{i+1}\) has exactly one unordered representation by two elements of \(C=\{c_1,\ldots,c_r\}\), allowing equal summands in the test. We do **not** need \(C\) to be Sidon on any other pair.

Take \(K\ge2\max C\) and \(N\ge K+3\). Prescribe unit margins on rows \(R_i=K-c_i-c_{i+1}\), columns \(c_i\), and diagonals \(K-c_i\), and zero everywhere else. The rows are distinct, since equality of two neighboring sums would identify their unordered pairs. Unit and zero margins force any occupied cell at row \(R_i\) to use a column \(c_j\) and satisfy \(R_i+c_j=K-c_k\), or
\[
 c_j+c_k=c_i+c_{i+1}.
\]
Hence the only possible columns are \(c_i,c_{i+1}\). Both positions exist on the staircase because their diagonals are at most \(K\). The residual row–column graph is one \(2r\)-cycle. Its only perfect matchings are the two alternating ones, and both meet all diagonal margins: choosing \(c_i\) gives diagonal \(K-c_{i+1}\); choosing \(c_{i+1}\) gives diagonal \(K-c_i\). The corresponding off-spine boards differ on all \(2r\) cells. All spine arcs stay fixed, so these are actual distinct labelled tournament boards, not abstract margin certificates.

## 2. Only the permutohedron's edges need private sums

Let \(B=2d-1\). Encode a permutation of \(0,\ldots,d-1\) as a length-\(d\) base-\(B\) integer \(c\). A sum of two codewords is carry-free, since the largest coordinate sum is \(2d-2\). Every codeword has the same sum of digits \(S\) and the same sum of squared digits \(Q\).

Suppose \(x,y\) differ by exchanging the **consecutive values** \(a,a+1\) in their two locations. The digit sums are even at all other sites, and odd only at those two. At every site the pair \((x_i,y_i)\) minimizes the sum of the squares of two integers with the prescribed sum, since it is the most balanced split. Now if another pair \(u,v\) of permutational codewords has the same integer sum, its digit sums agree site by site by the carry-free encoding. Its total squared-digit count is also \(2Q\). Thus every split of its digit sums must still be a coordinatewise minimum: equality globally implies equality at every site. Even sums have their split forced; at each of the two odd sites choose which side gets the high digit. Since each word must have digit sum \(S\), it gets the high digit at exactly one of those sites. The two resulting choices recover \(\{x,y\}\). This proves the required private sums on the consecutive-value-swap edges, including uniqueness against doubled codewords.

For completeness, a cyclic adjacent-*position* transposition listing of all permutations is given by the [Johnson–Trotter insertion construction](https://books.google.com/books/about/Generation_of_Permutations_by_Adjacent_T.html?id=WJ3WPQAACAAJ): for the next symbol, sweep it across each old word, alternating the direction at successive words. Within a block the new symbol moves one position at a time. At block boundaries it is held at an extreme and the old words differ by an adjacent swap. For \(d\ge3\) the number \((d-1)!\) of blocks is even, so the extreme is also the same across the cyclic seam; the \(d=2\) base is immediate. Invert each permutation to convert adjacent-position swaps into exchanges of consecutive values at possibly distant sites. Use this cycle for \(C\).

There are \(r=d!\) columns and \(c\le(d-1)(1+B+\cdots+B^{d-1})=(B^d-1)/2\); take \(K=B^d-1\). This gives the claimed orders and moves. For other orders, extend the staircase and prescribe zero margins on all new indices. For consecutive threshold orders the logarithms both have size \(d\log d+O(d)\), as does \(\log(d!)\); hence the lower bound remains \(N^{1-o(1)}\) for all large \(N\).

## 3. What this does and does not transfer

* [March S271's permutohedron inside the labeled reversal graph](https://github.com/eliottcassidy2000/math/commit/47f9435010ef44e921bd735bd9066e08deedac49) supplies an encoding across layers: one permutohedron Gray neighbor becomes one *row label*, not one legal step in the new margin fiber. The resulting legal edit changes almost linearly many arcs in the new board order. Forgetting the spine and its margin labels destroys the claim.
* [June's Sidon summand-graph ladder](https://github.com/eliottcassidy2000/math/commit/22558469feb6736753c3ada9c92961c21c06acfd) isolates additive ambiguity on physical sums. Only the queried edge sums need be private here; unrestricted Sidon would give a much smaller bank. This addresses no Erdős conjecture.
* [October seven-point sphere defect](https://github.com/eliottcassidy2000/math/commit/04f449d74770f8cece0b27fa206a658ab9b53b96) separates a zero quadratic defect from an apparent coordinate fit. Here the digit-square penalty is a sum of nonnegative integer deficits, so exact equality forces a balanced split at every marked coordinate.

Shannon's shared-support guard and Euler's support ledger motivated counting fibers only on marked coordinates where a collision changes reconstruction. The analogous lesson for Pollock is narrower: necessary projected congruences or linear moves do not supply jointly feasible integer witnesses. The theorem above is on tournament tomography and does not advance the five-tetrahedron existence claim by itself.

## Replay

The script generates cyclic codes, tests every unordered pair sum against the marked edge sums, verifies both matchings and unit margins, and exhausts the smallest projected cycle. It works on the actual integer coordinates, not on an assumed abstract cycle.

```js
function cycle(d){
 let p=[[0]];
 for(let k=1;k<d;k++){
  const a=[];p.forEach((w,i)=>{for(let j=0;j<=k;j++){
   const t=i%2?j:k-j;a.push([...w.slice(0,t),k,...w.slice(t)]);
  }});p=a;
 }
 return p.map(w=>{const v=[];w.forEach((j,i)=>v[j]=i);return v});
}
const ok=(v,k)=>{if(!v)throw Error(k)};
const rows=[];
for(let d=3;d<=7;d++){
 const W=cycle(d),b=2*d-1,K=b**d-1,n=K+3,r=W.length;
 const C=W.map(w=>w.reduce((s,v)=>s*b+v,0));
 ok(new Set(C).size===r,'Hamilton cycle vertices');
 const required=new Map(),cols=new Set(C),diag=new Set(C.map(x=>K-x));
 for(let i=0;i<r;i++){
  const j=(i+1)%r,w=W[i],v=W[j],diff=w.map((x,k)=>x===v[k]?-1:k).filter(k=>k>=0);
  ok(diff.length===2&&Math.abs(w[diff[0]]-w[diff[1]])===1&&w[diff[0]]===v[diff[1]]&&w[diff[1]]===v[diff[0]],'adjacent values');
  ok(!required.has(C[i]+C[j]),'distinct edge sums');required.set(C[i]+C[j],0);
 }
 let pairTests=0;
 for(let i=0;i<r;i++)for(let j=i;j<r;j++){
  const s=C[i]+C[j];if(required.has(s))required.set(s,required.get(s)+1);pairTests++;
 }
 ok([...required.values()].every(x=>x===1),'local Sidon property even with doubles');
 for(const s of required.keys()){
  const row=K-s;ok(row>=0,'legal row');
  let adj=0;for(const c of cols)if(diag.has(row+c)){ok(row+c<=n-3,'legal staircase');adj++}
  ok(adj===2,'only cycle edges allowed');
 }
 for(const k of [0,1]){
  const used=new Set();for(let i=0;i<r;i++){
   const j=(i+1)%r;used.add(K-C[i]-C[j]+C[(i+k)%r]);
  }
  ok(used.size===r&&[...used].every(z=>diag.has(z)),'both perfect matchings have all margins');
 }
 if(d===3){let fibers=0;
  for(let mask=0;mask<1<<r;mask++){
   const used=new Set();for(let i=0;i<r;i++)used.add((i+(mask>>i&1))%r);
   if(used.size===r)fibers++;
  }ok(fibers===2,'exact complete fiber');
 }
 rows.push({d,n,flipSize:2*r,pairTests});
}
console.log(rows);
```
