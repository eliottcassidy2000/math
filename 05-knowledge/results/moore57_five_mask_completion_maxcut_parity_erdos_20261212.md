# Completing five disjoint Moore-57 masks: a max-cut and parity certificate

**Proved, conditional on the input graph and five disjoint masks.** Fix an edge in a hypothetical degree-57 Moore graph. Suppose five saturated 225-edge induced matchings contain that edge and their other endpoints give disjoint masks on its 56×56 grid. On the 896 remaining cells the induced graph is 10-regular. The two missing masks exist if and only if its maximum cut has **4,032** edges, or equivalently if and only if deleting a perfect matching can make it bipartite. No balancing constraints are needed in the max-cut objective. An exact matrix identity measures the distance from equality using contact defects, and reduction mod 2 gives a linear filter with a mod-4 restriction on the remaining possible gaps. This does not assert that five masks, seven masks, or the degree-57 graph exist.

## The edge grid

Use the diameter-two Moore identity A²+A=56I+J (see [Hoffman–Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf)). For a saturated matching of 225 edges with endpoint set U, every exterior vertex has exactly nine contacts to U: their mean is 450·56/2800=9 and their mean number of pairs of contacts is (binom(450,2)−225)/2800=36. This gives zero variance. The internal count is one, so (A+8I)1_U=9·1.

For the retained edge uv, delete u,v and their other neighbors. These other neighbors form two banks of 56. Every remaining cell has exactly one neighbor in each bank, by the Moore condition. The two neighbors label the cell's row and column: every cross-bank pair has exactly one common neighbor, which must be a cell. No resident cell is adjacent to u or v, so there are 55 grid neighbors per cell. Each bank vertex sees the 56 cells of its row or column.

Each given mask has 448 cells, eight in every row and column, with one grid neighbor in the mask at a marked cell and nine at any unmarked cell. These assertions follow by restricting the contact equation above to the grid and to the two banks. Let H also denote the set of cells left after removing the five masks. Its induced graph has degree 55−5·9=10. A cell in a known mask has 55−1−4·9=18 neighbors in H; a bank vertex has 56−5·8=16. Write e for the indicator of the **whole** grid and p for the indicator of the two banks. With M=A+8I this gives
```
M 1_H = 18e + 16p.
```
This starts one step earlier than the six-mask complement rule: after six masks the residual graph is already a matching, whereas after five it need not be.

## Exact cut threshold and certificate

For B⊆H let s=2·1_B−1_H, extended by zero to the full graph, and write c for the size of the cut B | H∖B in H. The adjacency identity gives
```
M² = 15M + J,            sᵀMs = 18·896 − 4c.
```
Indeed A has eigenvalues 7 and −8 on the zero-sum space and degree 57 on constants. Thus M is positive semidefinite, c≤4032, and equality is equivalent to Ms=0. At equality M1_B=9e+8p. On the grid this is the one-inside/nine-outside contact rule, so the marked cells induce a matching. At each bank vertex it demands eight marked cells. In particular |B|=56·8=448, and adjoining uv gives a 225-edge induced matching. Replacing s by −s gives the other missing mask. The converse follows from the same contact equations. In particular the two missing masks at a perfect cut have eight cells in each row and column automatically.

The graph H has 4,480 edges, so exactly 448 edges remain uncut at equality, one at each cell. Conversely if deleting at most 448 edges makes H bipartite, the bipartition cuts at least 4,032 edges, forcing equality and certifying that the deleted edges form a perfect matching. Equivalently one can require a perfect matching D of H with |D∩C|≡|C| mod 2 for every cycle C, because then the indicator of E(H)∖D is a cut vector. The cut can be recovered by propagating its edge bits along a spanning tree. H is connected: otherwise two regular components give a zero-sum vector with adjacency Rayleigh quotient 10, exceeding the parent graph's 7 on its zero-sum space. Thus each such D gives a unique unordered split.

Now write Δ=4032−c and r=M1_B−9e−8p=Ms/2. For every trial, even unbalanced,
```
sum_v r_v² = 15Δ + (|B|−448)².
```
On H the squared defect is (number of neighbors on the same side −1)². On an old mask it is (contacts to B −9)², on the banks it is (contacts to B −8)², and at the retained endpoints it is zero. Thus a balanced cut one edge short of the bound has at most 15 failed contact equations. Conversely, zero defect is a complete certificate.

## Binary filter, information loss, and uniqueness test

Since 8 is even, every exact split satisfies the single affine system
```
A[:,H]·1_B = e             (mod 2).
```
Keep **all** rows of A: the system includes the row/column constraints and the five old masks, not just adjacency on H. An inconsistent right-hand side certifies non-completion before any integer search. For an affine candidate r is even everywhere and |B| is even because each of the 56 rows contains an even number of plus cells. The exact identity then gives Δ≡0 mod 4. A parity-passing candidate is either exact or has cut at most **4,028**. Moreover A1_H=0 mod 2, so candidate shores come in complement pairs. If the only null direction is 1_H, a consistent system leaves just one unordered pair to test over the integers.

Every nonzero kernel word D⊆H has size at least 58. All full-graph contact counts n_v=|N(v)∩D| are even. Therefore
```
57|D|/2 = sum_v n_v/2 ≤ sum_v binom(n_v,2)
        = binom(|D|,2) − edges(D).
```
The last equality counts common neighbors, one per nonadjacent pair and none for an adjacent pair. This is a distance bound for the binary filter, not a claim that its surviving words are exact splits.

## Independent degree-seven control

For Hoffman–Singleton, take the entire 36-cell grid (two masks, none prescribed). The corresponding matrix is A+3I, the contact target (A+3I)1_H/2 is 4 on cells and 3 on bank vertices, and the identity is sum r²=5(72−c)+(|B|−18)². The diagonal term **must** be retained in the mod-2 system at this degree. For the explicit pentagon model below, the 50×36 restricted parity system has rank 27. Its 512 ordered candidates split as follows:

| Cut size | Ordered candidates |
|---:|---:|
| 40 | 252 |
| 48 | 240 |
| 72 | 20 |

Thus ten unordered completions survive, and 492 parity-passing ordered candidates fail the exact test. The replay checks the Moore identity, visits every affine solution by binary elimination, and also checks the cut identity on 8,192 arbitrary signs. This is a finite control of the dictionary, not a degree-57 existence or enumeration claim.

## Three archive draws

- [March score versus parity](https://github.com/eliottcassidy2000/math/commit/2afd66bf44426946de827bdab26d75d044eb105c) provides the prototype of an affine binary syndrome with a hidden integer statistic. Here the degree-seven histogram explicitly measures how much information the syndrome loses.
- [July vertex-star flips](https://github.com/eliottcassidy2000/math/commit/f8b5054061a30ecf1292a13b7133dbb025dd0dc6) supplies the cut/cycle check. On the residual cell graph the exact cycle syndrome is the cycle length parity for the same-side matching, rather than zero.
- [October arithmetic cut completion](https://github.com/eliottcassidy2000/math/commit/2130e7633805521d4e24355c37596bd2cd79f044) distinguishes full matrix operators from spectral proxies. The scalar equality works here only because the Moore polynomial also controls the full integral residual, including uncolored boundary rows.

## Replay (plain JavaScript)

```js
console.log((function(){
const a=Array.from({length:50},()=>[]);
function edge(i,j){if(!a[i].includes(j)){a[i].push(j);a[j].push(i);}}
const id=(b,i,j)=>25*b+5*i+(j+5)%5;
for(let i=0;i<5;i++)for(let j=0;j<5;j++){
 edge(id(0,i,j),id(0,i,j+1));edge(id(1,i,j),id(1,i,j+2));
 for(let k=0;k<5;k++)edge(id(0,i,j),id(1,k,(j-i*k+25)%5));
}
for(let i=0;i<50;i++)for(let j=0;j<50;j++)
 if(a[i].filter(x=>a[j].includes(x)).length+Number(a[i].includes(j))!==(i===j?7:1))throw Error("Moore");
const H=Array.from({length:50},(_,i)=>i).filter(i=>i!==0&&i!==1&&!a[0].includes(i)&&!a[1].includes(i)),n=H.length;
const mark=a.map(L=>L.filter(v=>H.includes(v)).length);
const rows=a.map((L,i)=>H.reduce((z,v,j)=>z|((L.includes(v)||i===v)?1n<<BigInt(j):0n),BigInt((mark[i]+(H.includes(i)?3:0))/2%2)<<BigInt(n)));
const piv=[];let rank=0;
for(let j=0;j<n;j++){
 const p=rows.findIndex((v,i)=>i>=rank&&((v>>BigInt(j))&1n));
 if(p<0)continue;
 [rows[p],rows[rank]]=[rows[rank],rows[p]];
 for(let i=0;i<50;i++)if(i!==rank&&((rows[i]>>BigInt(j))&1n))rows[i]^=rows[rank];
 piv.push(j);rank++;
}
if(rows.slice(rank).some(v=>v!==0n))throw Error("inconsistent");
const free=H.map((_,i)=>i).filter(i=>!piv.includes(i));
if(free.length>20)throw Error(free.length);
function parity(x){let p=0n;while(x){x&=x-1n;p^=1n;}return p;}
const histogram={};let controls=0;const diff=[];
function visit(b){
 const s=Array(50).fill(0);H.forEach((v,j)=>s[v]=((b>>BigInt(j))&1n)?1:-1);
 const r=a.map((L,i)=>(3*s[i]+L.reduce((acc,j)=>acc+s[j],0))/2);
 let cut=0;for(const i of H)for(const j of a[i])if(j>i&&s[i]*s[j]===-1)cut++;
 const bal=s.reduce((x,y)=>x+y,0)/2;
 if(r.reduce((z,x)=>z+x*x,0)!==5*(72-cut)+bal*bal)throw Error("energy");
 return cut;
}
for(let mask=0;mask<2**free.length;mask++){
 let b=1n<<BigInt(n);
 free.forEach((j,k)=>{if(mask>>k&1)b|=1n<<BigInt(j);});
 piv.forEach((j,i)=>{if(parity(rows[i]&b))b|=1n<<BigInt(j);});
 const cut=visit(b);histogram[cut]=(histogram[cut]??0)+1;
 if(cut===72)diff.push(b.toString(16));
}
let z=97;for(let k=0;k<8192;k++){let b=0n;for(let j=0;j<n;j++){z=(Math.imul(1664525,z)+1013904223)>>>0;if(z>>>30&1)b|=1n<<BigInt(j);}visit(b);controls++;}
if(n!==36||rank!==27||histogram[40]!==252||histogram[48]!==240||
   histogram[72]!==20||Object.keys(histogram).length!==3)throw Error("histogram");
return {n,rank,free:free.length,histogram,unorderedSplits:diff.length/2,controls};
})());
```
