# Three-against-three rough-prime trade EXISTS far below the Andrica width

The [multiplicative Sidon veto](https://github.com/eliottcassidy2000/math/commit/76580d824bf6987cef4f5fa64de805378a335485) rules out every two-against-two trade in a square-root interval. Erdős asked about balanced 3×3 factor boards. The answer is decisively different at three: a Lo Shu magic square applied to a published nine-prime arithmetic progression gives an **actual** six-edge linear triprime grid with equal row-product and column-product totals, all six products in an interval vastly shorter than 2√X, and every factor above X^(1/4)√log X. This is an unconditional finite counterexample to any proposed three-trade exclusion based just on these width and roughness properties. It is not an Andrica counterexample.

Use the 92-digit first prime P0 from Table 3 of Dubner et al., [Ten consecutive primes in arithmetic progression](https://lygeros.org/wp-content/uploads/2019/12/S0025-5718-01-01374-6.pdf#page=5), nine-prime entry; the paper reports independent APRT-CLE and ECPP verification. Their common difference is d=210. Set n=P0−d, and arrange the nine primes n+jd, j=1..9 in the classic magic square

```
8 1 6
3 5 7
4 9 2
```

Each of the three rows and three columns sums to15, so their triple products have common leading terms n³+15dn². The respective pair-sum and product coefficients (multiplying d²n and d³) are:
rows (62,48),(71,105),(62,72);
columns (68,96),(59,45),(68,84).
All six products are distinct for n≫d, and the largest minus smallest is exactly 12d²n+60d³. Every factor occurs once in row products and once in column products, so the products of the three row numbers and three column numbers agree exactly. The six triples form the row-column grid, a linear hypergraph, without any two-trade contradiction.

The following integer replay uses the published first prime as a certified input; it does not claim to independently repeat the primality certification:

```js
let P0=99679432066701086484490653695853561638982364080991618395774048585529071475461114799677694651n;
let d=210n,n=P0-d,M=[[8,1,6],[3,5,7],[4,9,2]];
let lines=[...M,...[0,1,2].map(i=>M.map(r=>r[i]))];
let vals=lines.map(row=>row.reduce((a,j)=>a*(n+BigInt(j)*d),1n));
let lo=vals.reduce((a,b)=>a<b?a:b),hi=vals.reduce((a,b)=>a>b?a:b),X=lo-1n,H=hi-X;
if(vals.slice(0,3).reduce((a,b)=>a*b,1n)!==
   vals.slice(3).reduce((a,b)=>a*b,1n))throw Error("trade");
if(new Set(vals.map(String)).size!==6||H!==12n*d*d*n+60n*d**3n+1n)throw Error("width");
if(H*H>=4n*X||P0**4n<=X*700n**2n)throw Error("rough");
```

X has 276 decimal digits, so log X<700; the final roughness inequality proves P0 > X^(1/4)√log X. H has only 98 digits, far below 2√X. Thus the actual prime-factor requirements used in the hypothetical failed-gap analysis do NOT prohibit every balanced three-against-three trade. The base X here is simply one below the smallest product; we do not assert it is prime or that its encompassing interval lacks primes. Indeed Cauchy's separate large-guard-bank result shows many such rough composite structures can coexist with good prime gaps.

This also gives a conditional infinite family if the fixed admissible prime tuple n+d,...,n+9d occurs infinitely often; the displayed finite case already needs no such conjecture. More generally the cancellation of the linear shift term by the magic-square row/column sums explains the scale: factor perturbations contribute only second-order width O(d²n), while the Andrica width is Θ(n^(3/2)).

Roots: historical 3×3 binary-matrix magic square/tiling patterns, Pollock three-factor figurate sums, and 27-cell ternary tensor mixed differences. The obstruction pinpoints why a linear/Pasch-free hypergraph guard model cannot simply ban every higher balanced trade. Neither this construction nor the earlier two-trade prohibition settles prime adjacency.
