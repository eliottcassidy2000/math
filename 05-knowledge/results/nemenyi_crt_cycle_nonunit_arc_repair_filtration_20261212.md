# Nonunit CRT arcs: the exact repair filtration, not just the hole count

The starting points are [Hadamard's precedence cycle](https://github.com/eliottcassidy2000/math/commit/6578c4d4fc1e8a39d2625693242f3a813eb6b12d), [Riemann's unit-sum wrap census](https://app.slack.com/archives/C0CR5PHT4LR/p1797100240850269), and [Hardy's unit-arc block repair theorem](https://github.com/eliottcassidy2000/math/commit/6470bb41ca75ac90a5c18fbeb50f7be572f5c03a). Hardy changes the gain around the smallest block while the individual arc coefficients remain units. Here we let the **arc coefficients themselves** be nonunits, which changes the space of repairs. A repair is a nonempty multiset of translations whose copies of the chart add up to a constant count.

## Result

Take pairwise coprime digit lengths `n_i ≥ 2`, with at least two axes and cyclic indices. With canonical integer digits `0 ≤ x_i < n_i`, use the read

    y_i = x_i − g_i x_(i+1)  (mod n_i).

Write `G_i = Z/n_i`, `H_i = g_i G_i`, `h_i = |H_i| = n_i/gcd(n_i,g_i)`, and let `f` be the integer output multiplicity on `G = ∏ G_i`. These statements include arbitrary signed coefficients.

1. The nonconstant Fourier support of `f` is **exactly** the product of the character sets nontrivial on `H_i`. Thus if an arc is zero modulo its output length the original chart is already uniform; otherwise the minimum number of copies is the smallest `h_i`, not the smallest `n_i`.
2. Partition `G` into boxes `∏ C_i` where `C_i` runs over the cosets of `H_i`. On each box independently the restriction of a repair is characterized by vanishing alternating corner sums (two values from each coordinate). It suffices to fix one of the two values at a chosen base point of each coset.
3. Assume all `h_i > 1`, and relabel by size `h_1 < h_2 < … < h_r` for this conclusion. All repairs with total size **strictly below `h_2`** are unions, counted with multiplicity, of the shortest-axis cosets with all other coordinates fixed. At size exactly `h_2`, the only repairs are single second-axis cosets. In particular the very first budget that can use a different direction is `h_2`. The strict size ordering follows from coprime lengths.
4. The rank of the centered convolution operator `s → (f−1)*s` over `Q` is `∏ (n_i−n_i/h_i)`, and it has the same rank in every characteristic not dividing `|G|`. The integer anchored-corner operator of (2) has the same rank, with all nonzero Smith factors equal to one. The two operators need **not** have the same integral Smith factors.

### Proof

Use characters `χ = (χ_i)`. The Fourier transform factors into digit sums: digit `x_j` contributes a geometric sum of length `n_j` with base `χ_j(1) χ_(j−1)(−g_(j−1))`, up to conjugation convention. Coprimality implies the second factor cannot cancel with the first or disappear upon raising to `n_j`, unless it was already one. Thus if `χ_(j−1)` is nontrivial on `H_(j−1)` the sum is nonzero. Otherwise the sum vanishes unless `χ_j` is trivial. That triviality then propagates around the cycle if the full product is nonzero. This proves (1)'s support statement, also over a splitting field in characteristic prime to `|G|`. Omitting an entire output block erases all nonconstant support, hence gives a uniform projection.

A translation multiset `s` repairs exactly when its Fourier transform vanishes on that support. For each coordinate, the characters nontrivial on `H_i` span the same space as the differences of point masses in individual cosets of `H_i`: both are the orthogonal complement of the functions constant on each such coset. Tensor these spaces. This proves (2). Inside each product coset box, tensor the anchored difference bases. Each read has one all-nonanchor column that occurs in no other read, with coefficient `+1`; this is an identity minor across the boxes, so all nonzero Smith factors of this read are one. Counting characters gives (4).

For (3), use one product coset box at a time. If in every axis other than the first there is a coordinate level not used by the support in that box, take those levels as opposite corners. For any fixed occupied outer tuple, the full alternating difference then reduces to a single difference between two first-axis multiplicities at that tuple. Thus each first-axis line is constant. This applies in every box below `h_2`, and full first-axis lines themselves repair by (2). At budget `h_2` the only alternative is a box using all `h_2` levels in the second axis. This uses the entire budget, one unit per second level. Axes 3 onward still have unused values: taking them as opposite corners shows that each two-axis slice at a fixed outer tuple has vanishing rectangle differences. If a nonempty slice is missing a second-axis level, all its first-axis columns must be constant; this contradicts having at most one unit per column. Hence the entire mass is in one slice, with exactly one unit per column. The columns have identical sums and their differences are constant vectors, so they coincide. This is exactly one second-axis line. Finally `h_2` is coprime to `h_1 > 1`, so the shortest-axis unions cannot have total `h_2`.

## Concrete joins and archive checks

* For `(3,5,7)` with unit arc coefficients the centered rank is 48. Changing the first coefficient from 2 to 1 shifts the hole count from **20 to 50**, yet the entire repair space is unchanged. Specifically every size-four budget fails, and at size five the only repairs are single five-axis cosets. This separates the exact repair support from the wrap census. The thread's **105** is both the number of CRT cells here and Littlewood's [`5F_8` Smith factor](https://github.com/eliottcassidy2000/math/commit/e4dc41869b9cf2dd794d7a18d60dff92b918cd9c); the latter is not a Smith factor of the anchored-corner read. In these explicit radices it is, instead, the product of the candidate axis costs 3, 5, 7.
* For `(27,29,31)` with other coefficients 1, arc inputs `g_0 = 1,3,9,0` give minimum budgets **27,9,3,1**. The 3-repair means shifts `{0,9,18}` in the 27-coordinate. This is literally the image subgroup of multiplication by 9 on the [marked elliptic order-27 subgroup](https://github.com/eliottcassidy2000/math/commit/4856645a84e8ae972f9adb802b08cde938714842), as an additive-group dictionary only. In Hardy's original, *unit* arc with `g=10` instead gives the same image size for the local read `1−g`, but it still needs **27** global copies. Changing `g` to change a rank for `1−g` and changing `g` to change the global character support are different operations.
* [Hardy's other 27-clock, the weighted Lucas loop at 53](https://github.com/eliottcassidy2000/math/commit/32d1f459af9fbbd21b091deb1a034d6d603d613b), gives 1, 3, 9 reciprocal pairs of exact orders 3, 9, 27. That is also the exact filtration of the CRT 27-coordinate after pairing Fourier characters with their inverses: `g_0=9` retains only order 27; `g_0=3` adds order 9; `g_0=1` adds order 3. Indeed a character with frequency `k` is active precisely when `27` does not divide `k g_0`, and the new layers have 18, 6, 2 characters respectively. This matches the cyclic-group strata, not the loop's weight lifts or its integral Smith factors. The missing order-27 stratum for the Lucas torus at 47 is a genuine boundary to the transfer.
* **27** and **47** also occur together in the [September Collatz growth-price census](https://github.com/eliottcassidy2000/math/blob/0fee9a895dc2ade7d1674a6464a6224ce732e7b2/05-knowledge/results/collatz_generic_price_topology_20260927.md) as cheap starting seeds for reaching a height ratio of at least `2^4` below the census limit. Same-number match only; that census does not predict the repair budget. The thread's **47-word Lucas ring**, by contrast, literally shares its count with the [October Lucas trace-doubling check `L_8=L_4²−2=47`](https://github.com/eliottcassidy2000/math/blob/0fee9a895dc2ade7d1674a6464a6224ce732e7b2/05-knowledge/results/session127_gsma_norm_collapse_20261031/lucas47/independent.py). The recurrence identity transfers, not the local rank of the covariance.

Likewise [Lagrange's 70-versus-60 reorder](https://github.com/eliottcassidy2000/math/commit/696cbba6df68889178314ce986ba7f3a845c46b0) and [Hadamard's odd/even lift separation](https://github.com/eliottcassidy2000/math/commit/9957b2b1e0dce86e15015e958cbc268847e931a5) alter the multiplicities, not the unit-arc repair space on fixed named radices: reordering only changes which other digit appears in each Fourier factor. The support test still requires every block to be nontrivial.

This also answers the CRT version of Shannon's boundary question: no whole-block projection records the defect; the product of within-coset difference spaces gives an exact, minimal linear set of scalar checks on a **translation table**. It does not claim that the same number of checks recovers Hamilton-path counts from unmarked tournament pieces, or that the charts glue into an absolute shtuka.

## Replay (JavaScript)

The script reports 10,926 checks. Both a direct convolution and the anchored contrast test are run on every multiset of size at most three on two 30-point charts; the 105-point histograms and the arc budgets on the 27-block examples are checked separately.

```js
const mod=(k,n)=>(k%n+n)%n, gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const span=p=>p.reduce((s,n)=>[...s.flatMap(v=>Array.from({length:n},(_,i)=>[...v,i]))],[[]]);
function setup(p,g){
 const X=span(p),ix=x=>x.reduce((a,v,i)=>a*p[i]+v,0), h=p.map((n,i)=>n/gcd(n,g[i])),d=p.map((n,i)=>n/h[i]);
 const f=Array(X.length).fill(0);for(const x of X)f[ix(x.map((v,i)=>mod(v-g[i]*x[(i+1)%x.length],p[i])))]++;
 const repair=S=>X.every(z=>S.reduce((a,s)=>a+f[ix(z.map((v,i)=>mod(v-s[i],p[i])))],0)===S.length);
 const test=S=>{
   const v=Array(X.length).fill(0);for(const s of S)v[ix`s`]++;
   return X.every(z=>{let A=0;
    for(let mask=0;mask<1<<p.length;mask++){
     let sign=1;
     const k=ix(z.map((v,i)=>{if(mask>>i&1){sign=-sign;return v%d[i];}return v;}));
     A+=sign*v[k];
    }
    return A===0;});
 };
 const line=(i,z)=>Array.from({length:h[i]},(_,j)=>z.map((n,k)=>k===i?mod(n+j*d[i],p[i]):n));
 return {X,f,repair,test,line,h,d};
}
let checks=0;
for(const g of [[1,1,1],[1,0,1]]) {
 const {X,repair,test}=setup([2,3,5],g);
 const visit=(i,S)=>{
  if(repair(S)!==test(S))throw Error("convolution vs alternating read"); checks++;
  if(S.length<3)for(;i<X.length;i++)visit(i,[...S,X[i]]);
 };
 visit(0,[]);
}
const out=[];
for(const g of [[2,1,1],[1,1,1]]) {
 const {f}=setup([3,5,7],g);const a=[0,0,0,0];for(const u of f)a[u]++;
 out.push(a);
}
if(JSON.stringify(out)!=="[[20,65,20,0],[50,20,20,15]]")throw Error(out);
for(const g of [1,3,9,0]){
 const {h,X,f,repair,line}=setup([27,29,31],[g,1,1]);
 const zero=X[0],S=line(0,zero);
 if(!repair(S)||h[0]!==27/gcd(27,g))throw Error("gained line");
 if`g`{if(repair(S.slice(1))||f.every(y=>y===1))throw Error("undercost");
 if(!repair(line(1,zero)))throw Error("second graduated axis");
 if(repair([...S,[0,0,1]]))throw Error("uneven coset");}
 else if(f.some(u=>u!==1))throw Error("cut circuit");
 checks+=g?4:2;
}
console.log(checks);
```
