# Six colors are necessary and sufficient for odd unread torsion

In the [three-site unread register](https://github.com/eliottcassidy2000/math/blob/d4ad18ef46147254b9254fa19e2d4034f1596cad/research/fermat-gilbreath-three-site-unread-torsion.md), restrict to squarefree unread triples. Then:

* At most five colors never give odd torsion.
* At six colors, precisely thirty labeled masks give odd torsion. Every one has exactly six triples and torsion Z/3. Partition the colors into three pairs, orient them in a directed 3-cycle, and include the intact source pair with either vertex of the next pair, once per directed edge.
* For k≥2 pairs in a single directed cycle, the analogous unread mask has cyclic torsion of order |1−(−2)^k|/3. Its initial orders are 1, 3, 5, 11, 21. All of these are squarefree-inventory constructions, not a claim about primes.

## Proof of the cycle construction

Use the integral unread presentation: a triple imposes x_a+x_b+x_c=t. For each source pair, subtract its two rows to equate the two members of the next pair. These are unit pivots. Denote the common value of pair i by a_i. Translate a_0 to zero using the common gauge (and translate t by three times the gauge). The remaining cycle has 2a_i+a_(i+1)=t, so a_i=(1−(−2)^i)t/3 as an integer coefficient. Every forward step is a unit elimination and the final return imposes precisely ((1−(−2)^k)/3)t=0. More generally, use blocks of w−1 colors and inventories consisting of a full source block plus one vertex of the next block. The same argument yields one cyclic factor of order |Σ_(i=0)^(k−1) (−(w−1))^i|, with value zero meaning a free generator, not torsion. Width two gives only the ordinary parity closure on this connected cycle. Width three replaces the sign by a doubled sign. The width-three relation is also the exact unread object obtained by blowing up a directed cycle into twin pairs and keeping source pairs named; the cycle of length three is a tournament on the collapsed pairs.

## Sharp classification

For m=5, complementing each triple produces a pair relation with shared constant t'=Σ_i x_i−t, an integral change of variables. The two-site graph calculation in the cited note permits only 2-primary torsion. For m=4 use singleton complements, which are primitive, and for m≤3 there is at most one primitive row or no row.

For m=6, set x_0=0 and use six columns t,x_1,…,x_5. The exact census of all binomial(20,6)=38,760 choices of six rows gives absolute determinants 0,1,2,3 with respective counts 17,940;19,170;1,620;30. The replay checks that the thirty determinant-three row sets are exactly the 15 pair partitions, each with two cyclic orientations. There exists a full-rank row set, so any rationally independent set can be extended to six rows from the full library. Any odd torsion in a partial independent set has to divide the determinant of every such extension, since the product of its invariant factors is the gcd of its maximal minors and divides that determinant by expansion in those rows.

In a determinant-three cycle board the only mod-3 row dependency is the sum of all six rows: each column sum is a multiple of three, and the Smith quotient is exactly Z/3 from the unit eliminations. Consequently every proper subset is independent mod 3. A rank-deficient mask with odd torsion would have a rational basis already dependent mod that odd prime, which could only be 3 by the full-extension test. Its basis would have to be a proper subset of a cycle board, contradiction.

In a full-rank mask with odd torsion, some six independent rows must form a cycle board and no added row can remove the mod-3 rank defect. But the cyclic pair labels mod 3 are 0,1,2 with common sum target 1 after normalization. A triple using one from each pair gives 0, and a triple using two from one pair and one from another gives 1 exactly when it follows the cycle. Thus there are no other eligible rows. This proves the thirty-mask classification, not merely a determinant fixture.

The twisted return here is a different invariant from [functional-slab even-cycle rank loss](https://github.com/eliottcassidy2000/math/blob/f66c981a8948288ba4b3d018e1e0fe088173f6b9/research/gauss-gilbreath-crown-functional-slab-smith-law.md): the transfer is −2, not −1, and the common constant removes exactly one factor of 3 from the return. The [source/read distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/a5d4e754deb0107b728943ce42e06ea6b08e6154/concepts/marked-path-jet-comparison/three-site-unread-torsion.md) matters: this has no disconnected-shore capacity assumption or actual consecutive-prime realization.

## Exact replay

```js
function edges(m){let E=[];for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)for(let c=b+1;c<m;c++)E.push([a,b,c]);return E}
function determinant(A){A=A.map(v=>v.slice());const n=A.length;let old=1,sgn=1;for(let i=0;i<n-1;i++){
let k=i;while(k<n&&!A[k][i])k++;if(k===n)return 0;if(k!==i){[A[k],A[i]]=[A[i],A[k]];sgn=-sgn}
let d=A[i][i];for(let r=i+1;r<n;r++)for(let c=i+1;c<n;c++)A[r][c]=(d*A[r][c]-A[r][i]*A[i][c])/old;
for(let r=i+1;r<n;r++)A[r][i]=0;old=d;
}return sgn*A[n-1][n-1]}
function mat(E,m){return E.map(e=>[-1,...Array.from({length:m-1},(_,j)=>Number(e.includes(j+1)))])}
const E=edges(6),h={},w={},odd=[];function go(k,J){if(J.length===6){let x=Math.abs(determinant(mat(J,6)));h[x]=(h[x]??0)+1;w[x]??=J;if(x===3)odd.push(J.map(e=>e.join('')).join(','));return}for(let l=k;l<=E.length-6+J.length;l++)go(l+1,[...J,E[l]])}go(0,[]);
function match(S){if(!S.length)return [[]];return S.slice(1).flatMap((v,j)=>match(S.filter((_,i)=>i!==0&&i!==j+1)).map(M=>[[S[0],v],...M]))}
const expected=match([0,1,2,3,4,5]).flatMap(P=>[1,2].map(step=>P.flatMap((a,i)=>P[(i+step)%3].map(x=>[...a,x].sort().join(''))).sort().join(',')));
if(JSON.stringify(h)!=='{"0":17940,"1":19170,"2":1620,"3":30}' || expected.length!==30 || new Set(expected).size!==30 || odd.sort().join('|')!==expected.sort().join('|'))throw Error(h);
```
