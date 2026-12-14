# Exact distance-four entry repair after integer registered spectra

Give the full uniform registered characteristic-polynomial bank without noise. The additional labeled binary entries must correct **one wrong reply plus one known erasure**, or three known erasures. For n≥4 the exact number of fixed individual reads is
```
n=3a:     8a;
n=3a+1:   8a+4;
n=3a+2:   8a+6.
```
The lower bound holds even with repeats; the constructions use distinct entries. Order three needs nine. Order two cannot achieve distance four with distinct entries, and needs eight if repeats are allowed. At order one no repair is needed. This is the integer-spectrum version, not the modulo-two even-cut code.

## Graph conditions

The [binary spectral fiber theorem](https://github.com/eliottcassidy2000/math/commit/a3f6c2cab7bbb15b630561ac4ac1b795e567ab0e) and [sharp clean repair](https://github.com/eliottcassidy2000/math/commit/c0a6cf6d95e5967c6fd4a59298548d0b94129ae7) show that the difference sets which need protection are all proper nonempty balanced cuts and all unions of a same-side vertex pair. The [distance-three result](https://github.com/eliottcassidy2000/math/commit/51e6803a763e291c52e929ccd3c2bc4de356bcc7) uses the same graph criterion with a smaller threshold. At distance four require balanced cut size at least four and each same-side degree pair sum at least four, counting multiplicity. In particular, for opposite vertices x,y with t(x,y) probe edges, the balanced pair cut forces degree(x)+degree(y)≥4+2t(x,y).

## Lower bound and the residue-one obstruction

An isolated vertex forces all opposite degrees to be at least four, hence at least 4n reads. A leaf forces all opposite degrees at least three and its neighbor at least five, hence at least 3n+2 reads. These exceed the claimed optimum for n≥3. With degree at least two, every edge has endpoint degree sum at least six. Charge an edge 1/degree(x)+1/degree(y). The total charge is 2n and every edge contributes at most 3/4, with equality exactly for degree pair (2,4). This proves m≥ceil(8n/3).

If n=3a+1 and m=8a+3, the total loss from the all-3/4 edge charge is just 1/4. The contribution to loss at a degree-d vertex with d≥5 is at least d/4−1, so degrees ≥6 are impossible and at most one degree-five vertex is possible. A degree-three vertex costs at least 1/4 across its three incident edges; equality would require all its neighbors to have degree three and every remaining edge to have zero loss. But those degree-three neighbors require additional positive-loss edges: a pair of degree-three vertices can share at most one probe by the balanced-pair bound. Thus there is no degree-three vertex.

If there is one degree-five vertex, it spends the whole loss with degree-two neighbors. All edges then join degree-two to degree-four or degree-five vertices. The former shore in this degree partition has even total degree and the latter odd, impossible. If there is no degree-five vertex, any edge between two degree-four vertices costs exactly 1/4, so there must be just one; the other edges are degree-(2,4). Delete that edge. In the subgraph on high rows and low columns, the high degree sum is a multiple of four minus one, while the low degree sum is even, impossible (and symmetrically for high columns and low rows). This proves the extra read. The argument also excludes repeated probes at the supposed cheaper size.

At n=3, eight reads would have zero loss, forcing exactly two degree-four vertices. Both shores must have a degree-four vertex, since each shore has a degree-two vertex and every low neighbor is high. With one high vertex on each opposite shore, a low vertex would need two parallel edges to that same high vertex. The balanced pair cut forbids these parallels. At n=2 two complementary matching contrasts each require at least four total multiplicity, and doubling every entry attains eight.

## Sharp construction

Build two oppositely imbalanced components by subdividing every edge of two high-vertex multigraphs once. In the left component high vertices are rows; in the right they are columns. The doubled cycle on a≥2 highs is 4-edge-connected (at a=2 use four parallel edges), and extra high edges preserve that connectivity. Parallel high edges use distinct subdivision vertices, so the final entry bank has no repeated cell.

| n | High vertices (left, right) | Extra high edges over the doubled cycles |
|---|---|---|
| 3a | a,a | none |
| 3a+1 | a,a | one in each |
| 3a+2 | a,a+1 | one in the left |

This gives the required shore sizes and read counts. The two component imbalances have magnitude a in the first case and a+1 in the others. A cut of size at most three cannot split any component's high vertices, since each cut edge of the high multigraph requires a crossing somewhere along its subdivided path. Thus at most one low vertex can lie opposite its high component, as that costs two edges, and it changes the imbalance by just one. With a≥2 neither a whole single component nor that component plus or minus one low vertex can balance; the other whole-component choices yield only a trivial cut or a single unbalanced low vertex. All same-side pair sums are at least four.

For orders 3,4,5 the row-mask banks [7,7,7], [3,3,15,15], and [3,3,3,29,30] attain 9,12,14. The replay checks all balanced cuts through order 13 and the stated budgets. A disconnected optimal construction highlights the role of exact **balance** rather than whole-graph edge connectivity; the unit here is a labeled entry under intact exact spectra.

```js
const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
function good(n,E){
 const rows=Array(n).fill(0),cols=Array(n).fill(0);for(const [i,j] of E){if(rows[i]>>j&1)throw Error('duplicate');rows[i]|=1<<j;cols[j]++;}
 const t=x=>{const a=[...x].sort((a,b)=>a-b);return a[0]+a[1];};if(t(rows.map(pc))<4||t(cols)<4)return false;
 const max=(1<<n)-1,M=Array.from({length:max+1},(_,i)=>pc(i));
 for(let A=1;A<max;A++)if(M[A]<=n/2)for(let B=1;B<max;B++)if(M[A]===M[B]){
  let s=0;for(let i=0;i<n;i++)s+=M[rows[i]&((A>>i&1)?max^B:B)];if(s<4)return false;
 }return true;
}
function high(a,extra){const P=[];for(let i=0;i<a;i++)P.push([i,(i+1)%a],[i,(i+1)%a]);if(extra)P.push([0,1]);return P;}
function big(n){
 const a=Math.floor(n/3),j=n%3,h=j===2?a+1:a;
 const L=high(a,j!==0),R=high(h,j===1);
 return L.flatMap((e,i)=>e.map(u=>[u,h+i])).concat(R.flatMap((e,i)=>e.map(u=>[a+i,u])));
}
const small=[[7,7,7],[3,3,15,15],[3,3,3,29,30]];
for(let n=3;n<=13;n++){
 const E=n<6?small[n-3].flatMap((a,i)=>Array.from({length:n},(_,j)=>j).filter(j=>a>>j&1).map(j=>[i,j])):big(n);
 const m=n===3?9:8*Math.floor(n/3)+[0,4,6][n%3];
 if(E.length!==m||!good(n,E))throw Error(n);
}

```
