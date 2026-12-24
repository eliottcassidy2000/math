# Star-placed codes have a sharp Hamilton moment-blindness dictionary

The [Golay versus three Hamming gluing](https://github.com/eliottcassidy2000/each-problem/commit/7daaee8cb0bb400cdd0453afbbaa28c90676c35e) separates mean observations at the same query cost, and asks for dual supports avoiding H² as well. A single literal star gives an exact answer for the whole moment hierarchy, including sharp first failure.

Place the k code coordinates on k distinct arcs incident to one named vertex v, in a tournament on n≥k+1 vertices. Let C be any binary linear code and let d_even be the least positive even weight of its dual (infinity if none). Sample uniformly in a chosen coset on the star arcs, with all other arcs independently fair. Then every coset has the uniform-tournament Hamilton moments through order r **if and only if**
  2r < d_even.
The statement is for a fixed star placement; no arbitrary-placement claim is needed.

In particular at n≥25, the 24-coordinate extended Golay bank (12 free bits) preserves H, H² and H³ exactly for every coset, and fourth moment preservation first fails. The direct sum of three extended Hamming banks with the same size preserves H but already fails at H². Thus here the geometry itself makes even the Hamming tetrads invisible to the mean, but the difference returns at the next moment.

## Proof: only quadratic dependence on a named star, and strict top coefficients

Orient each star spin s_a relative to v→a. Condition on every arc outside the star. A Hamilton word uses at most two star edges, so H as a function of the star variables is a multilinear polynomial of degree at most two. More explicitly, words with v at an endpoint use one spin. An internal occurrence a→v→b gives a factor (1−s_a)(1+s_b)/4 times the count of compatible directed paths in the exterior on either side. Therefore the coefficient of s_a s_b in H is −1/4 times the total compatible count for the two possible ordered pairs of distinct neighbors; in particular it is nonpositive for every fixed exterior board.

For a set S of 2j star coordinates the degree-2j coefficient of H^j can only use j disjoint quadratic factors covering S. Every summand has sign (−1)^j or is zero. At an exterior transitive tournament every distinct unordered pair a,b has a positive compatible internal occurrence: put the later of a,b immediately before v, and the earlier immediately after v, partitioning the remaining vertices into two increasing paths ending and beginning at those vertices. All vertices before the earlier endpoint go to the first path, all after the later go to the second, and the intermediate vertices can go to either. Thus all quadratic coefficients are strictly negative on that exterior board. The degree-2j coefficient of H^j averaged over exterior orientations is strictly nonzero, of sign (−1)^j, for every S of that size.

After averaging the exterior, all odd-degree star coefficients vanish, because global arc reversal preserves H and the exterior distribution. Higher than 2r star coefficients of H^r vanish identically by degree. Thus if d_even>2r, every nontrivial star dual character is absent from each of the first r moments. Coset averaging preserves all of them. Conversely if d_even=2j≤2r, pick a least even dual word; the nonzero top Walsh coefficient of the jth moment just proved survives the coset projection. Orthogonality in the coset address rules out identical moment averages on all cosets. This gives a sharp first failure by degree and positivity rather than a heuristic weight comparison.

## Exact small replay of top-coefficient signs
On an exterior transitive order-four tournament, fix a central hub, enumerate all 16 star orientations, count Hamilton words by subset path DP and extract the full four-star coefficient of H². The coefficient must be strictly positive; even if the exterior is not transitive it is nonnegative. All 64 exterior masks at this order confirm that sign, with positive total (so the unconditional coefficient is positive). The star degree bound is all-order and the Golay application does not require enumeration at order 25.
```js
let total=0;
for(let z=0;z<64;z++){let s=0;for(let w=0;w<16;w++){let A=Array.from({length:5},()=>Array(5).fill(0)),k=0;
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){let b=i===0?w>>(j-1)&1:z>>k++&1;A[i][j]=b;A[j][i]=1-b}
let D=Array.from({length:32},()=>Array(5).fill(0));for(let i=0;i<5;i++)D[1<<i][i]=1;
for(let m=1;m<32;m++)for(let i=0;i<5;i++)if(m>>i&1)for(let j=0;j<5;j++)if(!(m>>j&1)&&A[i][j])D[m|1<<j][j]+=D[m][i];
let h=D[31].reduce((a,b)=>a+b),p=0;for(let t=w;t;t&=t-1)p^=1;s+=(p?-1:1)*h*h}
if(s<0)throw Error("sign");total+=s}
if(total<=0)throw Error("no witness");
```

Archive: [sphere-packing source](https://github.com/eliottcassidy2000/math/commit/7207e482906555e51f7315f95ef5b63c5349bb62), [spectral code dictionary](https://github.com/eliottcassidy2000/math/commit/815c029393a08ebbab06189c233c24f71817b967), and the [cut-switching orbit](https://github.com/eliottcassidy2000/each-problem/commit/5ab2f0e1cb566b6398e88b3817048946f35a7b2b) separate physical forest support from scalar moment coincidence. The next geometry question is how to compress the star into fewer vertices while retaining moment blindness; this proof does not find the minimal n for all such placements.
