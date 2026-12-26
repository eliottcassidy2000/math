# Twisted near cycles force a middle contact: C6 winding branch of Erdős #151

Work in the restricted rank25 nine-name C=3,A=9 chart on twelve sites, max folded near-degree ≤2. Names are distinct unordered balanced six-cuts. K60 takes values 60 on the same name, −10 on folded-near (literal overlap 1 or 5), +4 on overlap 2 or 4, and −3 on overlap 3. The inherited strict-localization closure is [here](https://github.com/eliottcassidy2000/each-problem/commit/4c50e294587d0da52c22716a02436e39c534f6de). [C9 physical swap carriers](https://github.com/eliottcassidy2000/each-problem/commit/961ad22b0b7d2f00474af5dd7f4d97e4c77ba9e8) motivate retaining a literal winding even when the folded graph is known.

## Universal winding charge

Orient a near-edge lift so that consecutive six-sets meet in five, i.e. differ by a single swap. Around a folded near-cycle, the final oriented six-set either equals the start (untwisted) or is its complement (twisted). **For every balanced cut B, each twisted near-cycle contains a name S with |B∩S|=3.** Indeed, along an oriented lift t_j=|B∩S_j| changes by at most one; at the end t_l=6−t_0. A walk from either side of 3 to the opposite side must hit 3 at an actual cycle name (or t_0 itself is 3). This is independent of the detailed swap carrier.

For nonnegative weights w on all names, W=Σw_i, let τ be the sum of the least weight in each vertex-disjoint twisted cycle (in a degree-two near graph cycles are disjoint). For every off-name B,
    Σ_i w_i K60(B,S_i) ≤ 4W−7τ.
In the nonnegative deficit budget c(B)=4W−Σw_i K60(B,S_i), such a repeat therefore pays at least 7τ. An external name cannot have +4 against an entire twisted component.

In particular put H=9I−A+C and solve Hw=d1, d=det H, w=adj(H)1. The nonnegative Cramer weights are the usual named harmonic weights. If W≥d but W−d<τ, the named normalized read equals 1 since Gw=(7d−3W)1 and every off-name read is strictly below 1 by the displayed winding bound. The denominator is positive (r=W/d≤9/7). Thus **even an overprice abstract chart can be strictly localized using winding**, without pretending that the off-name +4 maximum is attained simultaneously. The standard physical strict closure applies to max folded degree≤2 nine-name charts. When W<d use the earlier strict argument directly.

## Which short twisted cycles are possible?

In an induced folded near-cycle of length ≥5, swaps at cyclic distance 1 or 2 cannot share a physical site: for successive swaps an intersection would make the distance-two cut pair near or equal rather than the forced folded distance two; for swaps separated by one, their intersection with the intervening disjoint swap would make the distance-three pair near (or equal, depending coincidences) instead of nonnear. More carefully, if the first and third swaps share one site, their three-swap symmetric difference has size 4, which is allowed as a +4 distance-three pair; so the distance-two swap disjointness needs *additional* hypotheses (e.g. all distance-three name pairs folded to 3). We use it only in that hypothesis, as in the C7/C8/C9 equality carrier analysis. Under that hypothesis every site occurs in at most floor(l/3) swap positions. On a twisted cycle all 12 physical sites must occur an odd number of times. Thus for l=7 or 8 each occurs precisely once, impossible because there are 2l>12 swap occurrences. Length6 twisted is a geodesic: the six swaps are disjoint for the stronger reason that a path from a cut to its complement requires six replacements and exactly six are available. Length9 may have triple occurrences (the star case of the C9 carrier). No claim here that general overprice C7/C8 cannot twist without the distance-three hypothesis.

## Complete twisted C6 branch, all remaining three-name inventories

For a twisted six-cycle the geodesic property forces its two distance-two contacts to +4 and its opposite contact to −3, so its H-block has row sum 9. The remaining near components on three names are exactly P1+P1+P1, P1+P2, P3, C3. Form the minimal H with distance-two forced positives, forbid cycle's opposite positive chords, allow every other non-near pair to be optional +4. This is a superset of physically realizable signed records. Use exact monotonic pruning at W<d, since increasing a positive off-diagonal term decreases r=sum H^-1 1; the weights are nonnegative by the earlier diagonal-dominance argument.

All nonstrict records satisfy the stronger winding inequality W−d<min_{i in C6} w_i:
|Remaining near inventory|nonstrict masks by optional count|Exact solve calls|Minimum normalized margin (min w_C6−W+d)/d|
|---|---|---:|---:|
|P1 P1 P1|1|22|1/9|
|P1 P2|1,20|211|1/12|
|P3|1,18|172|8/99|
|C3|1,18,153,816|4048|1/63|

Total 1029 surviving abstract masks and 4453 exact Cramer solves. Hence **every twisted C6 component is excluded** in the nine-name max-degree-two chart, with no geometric census or residual matching search needed: all r<1 records were already strict, and every nonstrict record is strict after the winding charge. Untwisted C6 cases require different treatment.

## General exact free-repeat polynomial

For the equality budget (c(z)=0) and nonname cuts, retain only positive-weight names. Each must meet B in 2 or 4. Whenever two retained names are near, orient them as a literal swap. Their intersection with B changes by at most one, hence must remain constant: B contains either both swapped physical sites or neither. Form the union graph of all these physical swap pairs. If a retained near component is twisted, there are no free off-name cuts by the above middle-hit theorem.

Otherwise choose one oriented root R_j per connected retained-near component, and write D_1,...,D_b for the connected components of the physical swap graph, including isolates. All free cuts are exactly the union of D_i blocks with size six and each root intersection 2 or 4. Thus their unordered number is
    (1/2) Σ_{t_j∈{2,4}} [x^6 ∏y_j^t_j] ∏_{i=1}^b (1+x^|D_i| ∏y_j^|D_i∩R_j|).
If one wants strictly off-name cuts, remove any zero-weight name in that count. All positive-weight names are automatically absent. This explains why components, not only a Venn marginal, control the extra equality face; the retained-root constraints work even when different near components share physical swap sites. It recovers C9 free cut counts 3,1,1,1 untwisted, 0,0,0,0 twisted, as well as zero for twisted C6. Independently checked on these nine carriers and 100 deterministic random near charts (50,358 exact cut evaluations).

A second useful lower bound for overprice off-name cuts: any physical swap edge separated by B forces its two incident named intersection parities to differ. Thus odd-intersection names form a vertex cover of such separated near edges; charge edge ij by min(w_i,w_j) and divide by max retained near degree to lower-bound c(B)/7. For a retained degree-two graph one can instead solve the literal XOR constraints on each component, choose the smaller of the two possible odd-shore weights, and combine with the mandatory middle-hit bound. This prices partial physical cuts, not just the count of crossed swaps.

## Exact C6 replay
```js
const n=9;
function solve(H){let A=H.map(r=>[...r.map(BigInt),1n]),prev=1n;for(let k=0;k<n-1;k++){let p=A[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<=n;j++)A[i][j]=(A[i][j]*p-A[i][k]*A[k][j])/prev;prev=p;}let d=A[n-1][n-1],w=Array(n).fill(0n);for(let i=n-1;i>=0;i--){let a=d*A[i][n];for(let j=i+1;j<n;j++)a-=A[i][j]*w[j];if(a%A[i][i])throw Error();w[i]=a/A[i][i]}return {d,w,W:w.reduce((a,b)=>a+b,0n)}}
let expected=[[[1],22,1n,9n],[[1,20],211,1n,12n],[[1,18],172,8n,99n],[[1,18,153,816],4048,1n,63n]],row=0;
for(let type of ["P1P1P1","P1P2","P3","C3"]){let H=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?9:0));for(let i=0;i<6;i++){let j=(i+1)%6;H[i][j]=H[j][i]=-1;let k=(i+2)%6;H[i][k]=H[k][i]=1}
if(type==="P1P2")H[7][8]=H[8][7]=-1;
if(type==="P3"||type==="C3"){H[6][7]=H[7][6]=-1;H[7][8]=H[8][7]=-1;H[6][8]=H[8][6]=type==="C3"?-1:1}
let opts=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(H[i][j]===0&&!(i<6&&j<6))opts.push([i,j]);
let checks=0,counts=[],worst=null;function rec(k,depth){let {d,w,W}=solve(H);checks++;if(W<d)return;counts[depth]=(counts[depth]||0)+1;let min=w.slice(0,6).reduce((a,b)=>a<b?a:b),gap=min-(W-d);if(w.some(a=>a<0n)||gap<=0n)throw Error("winding strict");if(!worst||gap*worst.d<worst.gap*d)worst={gap,d};for(let j=k;j<opts.length;j++){let [a,b]=opts[j];H[a][b]=H[b][a]=1;rec(j+1,depth+1);H[a][b]=H[b][a]=0}}
rec(0,0);let [c,m,p,q]=expected[row++];if(counts.join()!==c.join()||checks!==m||worst.gap*q!==worst.d*p)throw Error("census")
}
```
Prior [nonnegative harmonic surplus budget](https://github.com/eliottcassidy2000/each-problem/commit/cff7f24e7e446c9cd9c06f0b988f2633b1f0d8ec) may also combine with the improved cutwise lower price.

## Archive crosswalk

- [Two-height fixed winding atlas](https://github.com/eliottcassidy2000/math/blob/102c7924afc01bcbc097c24c6f0f243450567fb5/research/gilbreath_two_height_walk_fixed_winding_odd_wheel_20261213.md) separates the folded carrier from a literal sign return.
- [Marked boundary lines](https://github.com/eliottcassidy2000/math/commit/6c6a433850b996b60ca36c71c3a1978d06aaa32d8) distinguish a lift from its projection, and [path-versus-cycle recurrence](https://github.com/eliottcassidy2000/math/commit/b84afeba39c2e1176522ec348463ce1393e2ee13) keeps cyclic return separate from a freely ended path.
- [Cheap-five repeat floor](https://github.com/eliottcassidy2000/math/commit/ae4f07a1edeffd695099a6b37b7ce1ab37228009) concerns the *physical* overlap graph, not this folded near graph. No unrestricted Erdős #151, Gilbreath, or Collatz conclusion.
