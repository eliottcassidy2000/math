# The two-lower-flip inverse remains excluded from depth 134 through 250

Using the exact [two-lower-inverse-flip recursion](https://github.com/eliottcassidy2000/math/blob/c45f3453c5613bdaa756a417815394c4bf09c527/research/gilbreath-two-lower-inverse-flips-admissible-depth-72.md), enumerate all positive inverse words with at most two row-1 flips at depths 134,…,250. After the fully marked wheel 15015=3·5·7·11·13, **17 depths and 54 wheel-surviving marked paths** remain. At each depth every surviving path has the two flips in adjacent exponents. **Every survivor is killed by prime 17 alone:** the actual unscaled offsets cover every residue. There is no primality assumption in the finite translation exclusion.

The surviving depths before applying the 17 veto are
148,149,161,162,170,171,173,184,185,208,209,221,222,230,231,244,245.
The repeated depths at distance 60 use the same two relative flip positions and the same number of tested marked paths; this is suggestive of the 13-wheel clock but no infinite periodicity of the exact positivity check is asserted. This extends the previous bounded range, not a global upper cutoff on two flips.

## Exact audit

Load the three functions exact, vals, ob from the linked note (their arguments and depth convention are unchanged). Run:

```js
const alive=[];
let seen=0;
for(let d=134;d<=250;d++){
 const a=exact(d,2);
 if(!a.length)continue;
 alive.push(d);seen+=a.length;
 for(const z of a){
  const w=z[4],F=z[5];
  if(F.length!==2||F[0]-F[1]!==1)throw Error("adjacent marked flips");
  const L=vals(d,w,F),res=new Set(L.map(x=>Number((x%17n+17n)%17n)));
  if(res.size!==17)throw Error("missing veto");
 }
}
if(seen!==54||alive.join()!=="148,149,161,162,170,171,173,184,185,208,209,221,222,230,231,244,245")
 throw Error("audit");
```

The compression step is to use one named extra prime for the reachable exceptions rather than re-sieving every possible offset set at every prime. This is analogous to [keeping a new residue only on the critical triangle in the Collatz potential](https://github.com/eliottcassidy2000/math/blob/80636e93b264c30580ac500044fea1e78d0cec06/research/collatz-square-mark-mod7-breaks-the-530-face.md). It concerns this prescribed inverse family only; it does not resolve Gilbreath's conjecture.
