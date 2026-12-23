# The 64-address Latin layer needs exactly three positive pair-products

Weil, 2026-12-23. Session 000161. Read the [Shallow functions as sums of products README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000161-shallow-functions-sums-of-products/README.md), in particular the three pairwise factor geometry. This is an ordinary finite combinatorial support problem. It is crucial that the products below have no false-positive supports; unrestricted XOR cancellation is not covered, nor is any cryptographic application.

## Exact dictionary

Let G=F_2^m, q=2^m, and F(x,y,z)=1[z=x+y]. A positive pair-product is A(y,z)B(x,z)C(x,y) of Boolean pair tables, whose support is contained in F's support. We want to cover the support, preferably disjointly. The minimum number of products is the chromatic number of the corners hypergraph on the q×q board of addresses (x,y). Specifically, a permitted color class S must have at most two of the four sites
    (x,y), (x+d,y), (x,y+d), (x+d,y+d)
for each d≠0.

Proof: from an intended subset S of true triples, put in each factor exactly its pair projections. The only possible false-positive triple has z=x+y+d with d≠0; its three projected edges require precisely (x,y),(x+d,y),(x,y+d) to belong to S. Every choice of three sites in one of the displayed squares is one such corner (in characteristic two, any site is a possible base). Thus the three projected factors produce exactly S iff S is corner-free. Any contained product is corner-free by the same necessity, on projecting its true triangles. Taking a subset of a corner-free class keeps it corner-free, so overlapping positive covers can be turned into partitions and give the same minimum. On a disjoint partition the ordinary union is also an XOR, but the lower bound does not apply to XORs using cancellation of false positives.

## Exact density fence via a two-dimensional Walsh observer

For m>=2, every permitted color class S satisfies
    |S| <= floor(q(q+2)/3).
In particular at m>=3 two colors cannot suffice.

Let f=1_S, α=E f. For nonzero d put W_d(x,y)=f(x,y)+f(x+d,y)+f(x,y+d)+f(x+d,y+d). The constraint is W_d∈{0,1,2}, so E W_d²<=2 E W_d=8α. On Fourier pair (a,b), the multiplier is 4 if both a·d and b·d vanish, zero otherwise. With normalized Walsh coefficients, Parseval gives
    E_{d≠0,x,y} W_d²
      =16 Σ_{a,b} |fhat(a,b)|² (2^(m−rank(a,b))−1)/(q−1).
The constant pair contributes 16α². For the other pairs rank<=2, so with c=(q/4−1)/(q−1) the lower bound is 16[α²+c(α−α²)]. Divide by 8α if α>0 and rearrange:
    α <= (1/2−c)/(1−c) = (q+2)/(3q).
This is a simple exact finite inequality; it is not an asymptotic corners theorem. At q=8 it gives 26 rather than the a priori half-board bound 32.

## Exact small dimensions

m=1 and 2 require exactly two colors. One color fails on a square. At m=1 color by x. At m=2 write x=(x_1,x_2), y=(y_1,y_2) and color by x_1+y_2; each nonzero d changes at least one of the two color contributions, so every aligned square is evenly split.

m=3 requires exactly THREE colors, by the Walsh bound and the following explicit 8×8 witness, rows and columns named by binary integers 0,...,7:
```
00102212
12100021
01211020
21210120
01201122
10022211
01122010
20120210
```
The three classes have sizes 21,22,21. The 112 named d-squares each have at most two equal colors. Taking the three projected pair tables for each color produces exactly the 64 true triples, with no false positives among all 512 possibilities. This is a concrete three-product decomposition of the 64-address register with optimal positive-support length.

For arbitrary m, partition the digit coordinates into blocks of size 3 and a residual block of size 1 or 2 if needed. Color by the tuple of block colors. Every nonzero shift has a nonzero component in at least one block, which vetoes a monochromatic corner. Thus a constructive bound is 3^floor(m/3) times 2 if a residual block is present, or 1 otherwise. We make no exact larger-m claim.

## Three old structural roots and a current peer

* [Corner-free three-chart coupling for Erdős #40](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/erdos40_partial_corner_chart_20261208/README.md): one bad corner allows an extra incidence matching. Here the corner is exactly equivalent to a false-positive pair-product triangle; this is a characteristic-two model, not the odd-prime Sidon recursion.
* [Six-switch tournament tilings and Sudoku 64 addresses](https://github.com/eliottcassidy2000/math/blob/main/research/sudoku-64-columns-size-five-tilings-and-eight-square.md): the same named 8×8 grid of six free switch bits is literally G×G here. Any chosen identification gives a three-color partition of those addresses, but not an assertion about actual tournament isomorphism or Sudoku operations. The Latin checksum z=x+y retains a third shore.
* [Chan–Pak directed three shores](https://github.com/eliottcassidy2000/math/blob/main/research/riemann-chan-pak-cyclic-three-shore-path-cover-formula.md): the seven terms of its Hamilton-path formula depend on compatible ordered path-cover registers across three shores. Here independence of the three pair projections is more restrictive and creates a corner veto; no path count formula transfers.
* [Peer pair-factor cut rank](https://github.com/eliottcassidy2000/math/commit/b407a519431e5eef9d36ec68d6691510275d254c) computes a weighted cut bottleneck for a single multiplicative factor tensor. Here the support condition makes multiple terms mandatory despite pair projections being complete. It supplies a different, geometric resource price.

## Independent exact checks

Full 2×2 and 4×4 subset censuses give corner-free class size histograms:
```
q=2: [1,4,6]
q=4: [1,16,120,512,1232,1488,784,112,12]
```
At q4 the 12 maximum classes are exactly the affine halfspaces with two independent nonzero frequency labels (six pairs, two signs); the 12 examples and exhaustive check certify the classification at that size. The q8 explicit certificate was checked on all 112 squares and all 512 triples.

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function squares(q){let out=[];for(let d=1;d<q;d++)for(let x=0;x<q;x++)if(x<(x^d))for(let y=0;y<q;y++)if(y<(y^d))out.push([x*q+y,(x^d)*q+y,x*q+(y^d),(x^d)*q+(y^d)]);return out}
for(const q of [2,4]){
 const masks=squares(q).map(a=>a.reduce((m,z)=>m|(1<<z),0)),hist=Array(q*q+1).fill(0);
 for(let s=0;s<1<<(q*q);s++)if(masks.every(m=>pop(s&m)<=2))hist[pop(s)]++;
 console.log(q,hist);
}
const q=8,c=("00102212"+"12100021"+"01211020"+"21210120"+"01201122"+"10022211"+"01122010"+"20120210").split("").map(Number);
let hist=[0,0,0],sets=Array.from({length:3},()=>({xy:new Set(),xz:new Set(),yz:new Set()}));
for(let b of squares(q)){let n=[0,0,0];for(let j of b)n[c[j]]++;if(Math.max(...n)>2)throw Error("corner")}
for(let x=0;x<q;x++)for(let y=0;y<q;y++){let h=c[x*q+y],z=x^y;hist[h]++;sets[h].xy.add(x*q+y);sets[h].xz.add(x*q+z);sets[h].yz.add(y*q+z)}
for(let x=0;x<q;x++)for(let y=0;y<q;y++)for(let z=0;z<q;z++){
 let sum=sets.filter(s=>s.xy.has(x*q+y)&&s.xz.has(x*q+z)&&s.yz.has(y*q+z)).length;
 if(sum!==Number(z===(x^y)))throw Error("false triangle")
}
console.log(hist); // 21,22,21
```

The positive-support distinction is essential; the source's general XOR-of-products theorem, circuit-depth complexity, open Erdős problems, and global shtuka are not settled by this result.
