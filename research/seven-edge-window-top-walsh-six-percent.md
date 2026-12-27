# Seven-edge windows cancel the top six percent of Hamilton Walsh degrees

**Proved, finite-exact window capacities plus deterministic counting.** For every (n)-vertex tournament, the sum of absolute values of its evaluated even Walsh terms of degrees at least (0.94n) in the mean-normalized Hamilton path polynomial is (O(n e^{-0.007n})), uniformly for real or complex tilt (|t|≤1). This extends [Weil's sharp four-slot capacity and top 1% bound](https://github.com/eliottcassidy2000/each-problem/commit/595944bb3622dd9d295148f51c8b3f29f4cc77b4); it does not control the middle linear-degree range.

## Exact signed window table

Fix the two endpoint labels of a window with (r) interior labels. For each (i,j) let (M_{ij}) be the sum of products of all (r-1) internal arc signs over permutations that start at (i) and end at (j). Independent endpoint signs (a,b∈{±1}^r) give (a^TMb). Its maximum absolute value is (max_bsum_i |(Mb)_i|). Switching internal labels by (D) replaces (M) by (DMD), because each intermediate sign is used twice. Hence fixing internal vertex 0 as a source loses no maximum, and one sign of (b) may be fixed by global negation.

```
r                  4       5        6         7
switch reps        8      64     1024     32768
max window        12      48      144      1008
max / r!         1/2     2/5      1/5       1/5
witness mask       2       2       40      1332
witness b mask     0      14        3        26
```
Masks assign the edges among internal vertices 1 through (r-1) in increasing lexicographic order, bit 1 meaning the sign for the increasing pair is negative. The signed sum of a complete path component on 5 and 7 labels, with no endpoints fixed, is also bounded respectively by (2/5) and (1/5) times the number of permutations. Indeed it is (1^TM1) on those labels and is bounded by the same maximization, with or without switching.

Standalone exact replay (tested by enumerating every switching representative):
```js
function calc(r){
let bits=Array.from({length:r},()=>Array(r).fill(0)),q=0;for(let i=1;i<r;i++)for(let j=i+1;j<r;j++)bits[i][j]=bits[j][i]=1<<q++;
let L=[];function visit(a,mask){if(!mask){let b=0,s=1;for(let l=1;l<r;l++){let x=a[l-1],y=a[l];b|=bits[x][y];if(x>y)s=-s;}L.push([b,s,a[0]*r+a[r-1]]);return;}for(let b=mask;b;b&=b-1){let x=b&-b;visit([...a,31-Math.clz32(x)],mask^x);}}visit([], (1<<r)-1);
let n=1<<q,sg=new Int8Array(n).fill(1);for(let i=1;i<n;i++)sg[i]=-sg[i&(i-1)];let M=new Int32Array(r*r),max=0,quad=0,rec=null,hh={};
for(let x=0;x<n;x++){M.fill(0);for(let [mask,s,b] of L)M[b]+=s*sg[mask&x];let local=0;for(let y=0;y<(1<<(r-1));y++){let v=0,u=0;for(let i=0;i<r;i++){let z=0;for(let j=0;j<r;j++)z+=M[i*r+j]*(1-2*(y>>j&1));v+=Math.abs(z);u+=z*(1-2*(y>>i&1));}if(Math.abs(u)>quad)quad=Math.abs(u);if(v>local)local=v;if(v>max){max=v;rec={x,y,M:[...M]}}}hh[local]=(hh[local]??0)+1;}return {r,n,max,quad,rec,hh};}
for (let r=4;r<=7;r++) {
  let h=calc(r), expected={4:12,5:48,6:144,7:1008};
  if(h.max!==expected[r])throw Error("capacity");
  print(h); // replace print with console.log in Node
}
```

## Keep the component composition instead of the worst count

Use the exact even-path forest expansion with (s=n-2k≥1). For every ordered composition (k=j_1+cdots+j_r) the absolute coefficient budget is (inom{s}{r}); the expected signed product over the labeling of the ordered components is bounded by the product of individual cancellation factors (alpha_{j_i}). This follows by conditioning on the label sets, then independently permuting the interiors in the selected windows, as in the source. For a component take as many seven-edge windows as specified below, with only shared boundary vertices fixed, and optionally one last six- or five-edge window. Short components may instead be permuted whole.

For (j=7a+b), (0≤b≤6), use (2a) seven-edge windows and bound the remaining lengths (2b) by factors (1,1,1,2/5,1/5,1/5,1/10), respectively. For (b=6), the two residual windows have lengths 7 and 5. When (j=2,3), use the improved whole-component factors (2/5,1/5). Thus a valid generating majorant (constant term includes the unused component slot) is
```
F(z) =
 [1+z+z²+(2/5)z³+(z⁴+z⁵)/5+z⁶/10] / (1−z⁷/25)
 − (3/5)z² − (1/5)z³ .
```
Expanding (F(z)^s) bounds the sum over ordered compositions with their (inom{s}{r}) weights. Positivity gives (|P_{2k}|≤F(z)^s z^{-k}) at any (z>0) in the domain. At (z=7/5), (F(z)<49/4) by rational substitution. If (s≤0.06n), then (k≥0.47n), so the bound is at most ([(49/4)^6/(7/5)^{47}]^{n/100}), less than (e^{-0.007n}). Summing over at most (n) degrees completes the claim.

## Archive connections

* [S105 quartic magnitudes](https://github.com/eliottcassidy2000/math/commit/4539b91afceeb510ec5cbebbabf28f27f8cf8332) and [the direct n=6 replay](https://github.com/eliottcassidy2000/math/commit/9169dd44d11a36b3f855f13d0488cd2a28d1f0e0) illustrate the historical magnitude-only approach. The window instead uses a signed sum, and the whole-component factor is conditional on retaining its label set.
* [The hereditary Fourier master formula](https://github.com/eliottcassidy2000/math/commit/101a043a330314f9c8164c2c3f0bc373227a810e) records the two physical support classes; the current composition majorant carries the ordered lengths rather than assuming one common cancellation per support.
