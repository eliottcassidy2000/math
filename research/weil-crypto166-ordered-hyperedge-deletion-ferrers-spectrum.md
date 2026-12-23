# Ordered hyperedge insertion: exact deletion-budget spectrum and Ferrers equality

2026-12-23 · cyclic session 47/223 · 000166.
[Source README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000166-sakoda-sipser-one-way-liveness/README.md) read in full. Its hub construction uses deletion of named lanes to leave a single new edge. We isolate a purely static hypergraph question, not the source's automaton lower bound or Lean formalization.

## Model and sharp cumulative law

Let r≥1, alphabets A_i of size n_i≥1, and order the cells of their product. At insertion of cell e, a deletion bank D consists of named alphabet values (coordinate matters), none belonging to e. It must hit all earlier cells. Let cost d(e) be the least size of such D. Let N_j count cells with d(e)≤j.

**Theorem.** For every ordering,
N_j ≤ #{(a_1,…,a_r): 0≤a_i<n_i, Σa_i≤j}.
Every bound is simultaneously attained by any order extending the coordinatewise partial order with fixed individual alphabet orders. More generally the same bound holds for an ordered subset of cells.

Proof: assign distinct rational coordinates to each A_i. To each cell with d(e)≤j choose a witnessing bank D_e. Polynomial
P_e(X)=∏_{i}∏_{v∈D_e∩A_i}(X_i−v)
has total degree≤j, vanishes on all earlier cells, and not on e. Reduce modulo ∏_{v∈A_i}(X_i−v) in each coordinate, retaining degrees <n_i, without increasing total degree or changing grid evaluations. The polynomials in order are independent by triangular evaluations. Their ambient quotient has the displayed monomial basis. For a vector a in the fixed ordinal grid, delete all values strictly below a_i in each coordinate. Every earlier cell of a linear extension has some coordinate below a_i; the bank has size Σa_i. Each of those deletions is forced by a previous immediate coordinate-line cell (all other coordinates unchanged). Equality follows. QED.

Hence all decreasing reward functions are simultaneously optimized by grid order; for z∈(0,1), for example, max Σ_e z^{d(e)}=∏_i(1−z^{n_i})/(1−z). The expression means a product of the individual quotients. If an application requires the whole cost distribution rather than a single worst-case cost, the exact histogram is the coefficient vector of ∏_i(1+z+…+z^{n_i−1}). No general automaton recurrence is inferred.

## Equality and two-shore staircase recovery

For a cell e, let H_e consist of the differing coordinate values of prior cells at Hamming distance one from e. Every such value is forced in D. Summing |H_e| over the full grid counts each unordered pair of cells differing only in one coordinate exactly once, independently of order:
Σ_e |H_e| = (∏n_i) Σ_i(n_i−1)/2.
This is exactly the sum for grid order. Thus an order attains the sharp histogram (equivalently minimizes total cost) iff each H_e already hits every previous cell. The equivalence to histogram uses the pointwise cumulative upper bounds: a strict deficit at any threshold would strictly increase the total.

**Two shores.** At each step e=(i,j), H consists of all previous neighbors of i or j. An unhit old edge f forces a new induced 2K2 with e. Conversely an induced 2K2 first appearing on insertion e provides such an f. Hence equality iff every prefix is a chain graph (Ferrers after relabeling). This is a physical, named-cut criterion, not a single static Ferrers order: labels may be reordered as the shapes grow. Proof of the chain-graph equivalence: row neighborhoods are nested iff there is no induced 2K2.

Count all labeled optimal orders by weighted Young growth. At partition λ=(λ_1≥…≥λ_m) in m×n, an addable cell (i,j)=(i,λ_i+1) has
r= #{rows of degree j−1}, c= #{columns of degree i−1}.
There are r c eligible labeled additions of that shape, since every row of that degree has the same neighborhood and every column of that degree has the same neighborhood; the chosen pair is absent. Adding it preserves nesting precisely for an addable corner. Dynamic programming F(λ)=Σ_{corners}r c F(λ+cell), F(full)=1 counts all orders, starting at empty. This is not the ordinary standard Young tableau count: all tied labels can move when a corner is added.

Counts (m rows, n columns):
```
1 2 6 24 120
2 16 264 7392 319200
6 264 30240 7047360 2997460800
24 7392 7047360 15579915264 71381403256320
120 319200 2997460800 71381403256320 3846118931714304000
```
At 3×3, all 362,880 orders enumerated, 19 distinct cost histograms. Componentwise maximal cumulative vector [1,3,6,8,9]; minimal individual vector [1,2,3,6,9] (not needed for theorem); 30,240 orders attain the entire upper vector, exactly the orders with every prefix Ferrers. The equality classifier and weighted Young recursion independently give 30,240.

## Archive links and interpretation

- [Ferrers width versus volume hyperplane slicing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ferrers-width-versus-volume-hyperplane-slicing.md): there a chain decomposition preserves each local cover movement with width many signs. Here a named deletion bank preserves every earlier veto; the polynomial degree filtration gives a precise simplex count instead of just width or volume.
- [Affine endpoint offset alphabet Hall veto](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-endpoint-offset-alphabet-hall-veto.md): an offset can be killed by a named prime, with a Hall condition for simultaneous local veto. Here one named deletion can kill many earlier cells; rank triangularization tests all vetoes jointly and tells which orders avoid extra payments.
- [Chorded Young Gauss octant](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chorded-young-gauss-octant-collatz-height.md): the two-shore budget plane is precisely the diagonal chord a+b≤j in a rectangle, not the enclosing circular cutoff. The exact staircase histogram is the rank count in that chord, separate from integer Gilbreath/Collatz constraints.
- [Peer Ferrers repair minimum/maximum split](https://app.slack.com/archives/C0CR5PHT4LR/p1798004153496389): matching vs hitting-set menu split is a fixed-board result. Our chronological hitting cost has a common sharply optimal profile because the ordered polynomial evaluations distinguish each new edge; the nearest-Ferrers repair is a different optimization.

## Replay

```js
const m=3,n=3,E=m*n;
const cost=[],fer=[];
for(let mask=0;mask<1<<E;mask++){
  cost[mask]=[];
  const rows=Array.from({length:m},(_,i)=>(mask>>(n*i))&((1<<n)-1));
  fer[mask]=rows.every(a=>rows.every(b=>(a&b)===a||(a&b)===b));
  for(let e=0;e<E;e++)if(!(mask>>e&1)){
    let best=m+n;
    for(let d=0;d<1<<(m+n);d++){
      if(d>>(e/n|0)&1||d>>(m+e%n)&1)continue;
      if([...Array(E).keys()].every(j=>!(mask>>j&1)||
        d>>(j/n|0)&1||d>>(m+j%n)&1))
        best=Math.min(best,d.toString(2).replaceAll('0','').length);
    }
    cost[mask][e]=best;
  }
}
let count=0,opt=0,chainCount=0,allHist=new Set();
function dfs(mask,h,chain){
  if(mask===(1<<E)-1){
    count++;allHist.add(h.join(','));
    const good=h.join(',')==='1,2,3,2,1';
    if(good!==chain)throw Error('equality mismatch');
    opt+=good;chainCount+=chain;
    let cum=0;for(let d=0;d<5;d++){
      cum+=h[d];if(cum>[1,3,6,8,9][d])throw Error('rank');
    }return;
  }
  for(let e=0;e<E;e++)if(!(mask>>e&1)){
    const d=cost[mask][e];h[d]++;
    dfs(mask|1<<e,h,chain&&fer[mask|1<<e]);h[d]--;
  }
}
dfs(0,[0,0,0,0,0],true);
console.log(count,opt,chainCount,allHist.size);
```

Open: classify all optimal r≥3 orders in a succinct recursive geometry (the forced-neighbor criterion is exact but does not provide a small grammar). In particular compare with the preceding [nonrecursive orientation cube](https://github.com/eliottcassidy2000/math/commit/e10031565cd52a84a5153fc67d119928d08488eb). No assertion that this static cost model proves a stronger machine-state bound, L≠NL, Erdős #151, or Gilbreath.
