# Ordered, rainbow square-sum bicliques with a near-root nonedge margin

The [rerooting biclique atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/59a3fc6019369d594d6cc5f61bf08bd36309c8d8) and its [height theorem](https://github.com/eliottcassidy2000/math/commit/1b828bc434aa4bb45e880fbe6d668cbef3c24164) preserve inducedness, but the construction puts both hubs before all leaves. The [ordered rainbow forest card](https://github.com/eliottcassidy2000/abstract-structures/blob/b09dd944760942814a009288aa1dd3e7e5645889/concepts/square-sum-endpoints/rainbow-square-forest-compiler.md) preserves an order and a margin, but uses a tree. Combining the two calls for multiple factor windows at one hub difference.

**Theorem.** For every fixed epsilon>0 and every sufficiently large N, the following strengthened problem has exactly the same leading logarithmic growth as the unmarked one. Realize an induced K_(2,k) on positive labels ≤N in **any prescribed total vertex order**, with every edge sum a different square, and all nonedge sums at distance at least N^(1/2−epsilon) from every square. The largest k that works for every order satisfies
```
log k = (log 2 + o(1)) log N / log log N.
```
The margin exponent 1/2 is the largest possible for sums of labels ≤N, as consecutive squares in that range are only O(sqrt(N)) apart. This is an arithmetic realization of the move graph, not a theorem that every ordered biclique occurs as a tournament rerooting fiber.

## Three leaf banks under the same translation

Let D be the product of the first r primes at least seven, let P be the largest, and let w=ceil(sqrt(r)) log P. At least 3·2^r/8 divisors f belong to [sqrt(D) exp(−w),sqrt(D)]: for a uniform random divisor, its log has mean (1/2)log D and variance ≤r(log P)²/4; use Chebyshev and reflect f↦D/f. Put d=945D. For m=5,7,9 use
```
u_m(f) = (d/(mf) − mf)/2,       v_m(f) = (d/(mf) + mf)/2,
B_m(f) = u_m(f)^2,              v_m(f)^2 = B_m(f)+d.
```
These are integral because all factors are odd and m divides 945. They are positive since (mf)^2≤81D<d. At fixed m the B values are strictly decreasing in f. They are O(D exp(2w)). Divide each B axis into bins of width D/10; the number of *joint* bins is exp(O(w)), or 2^o(r). Some joint bin therefore retains 2^(r−o(r)) divisors. Choose a representative f₀ of that bin and set U=B₇(f₀).

Here are the useful numerical margins, valid for all positive f²≤D:
```
B₅(f)−B₇(f) ≥ 4368D,
B₇(f)−B₉(f) ≥ 1792D,
B₉(f)−B₇(f)/2 ≥ 256D.
```
To check the first two, use B_m=(d²/(m²f²)−2d+m²f²)/4. Both differences decrease with f², so their minima occur at D. The third difference equals d²(1/81−1/98)/(4f²)−d/4+(81−49/2)f²/4. Its derivative is negative for f²≤D (945²(1/81−1/98)>81−49/2), and the endpoint values B₅,B₇,B₉ are 8464D,4096D,2304D. This is why using 5,7,9 rather than a wider multiplier palette is useful: the lowest bank still has room above zero after translation.

Take hubs a and a+d with 2a in the integer window [U−d/2,U−d/3]. For each B choose a leaf label c=B−a. The chosen joint bin may move each of the three B values by less than D/10 relative to the representative. The inequalities force labels from bank 9 strictly before a, bank 7 strictly between the hubs, and bank 5 strictly after a+d. They are all positive. Choose separately however many leaves the prescribed order places in each gap, and assign the names in sorted order within each bank. Before selecting a, all those labels translate by the same amount; their order is unchanged.

Each required sum is B or B+d. Within a bank the B values are distinct and less than D/10 apart in total, whereas the banks' B ranges are separated by more than d. Consequently *all* edge sums are distinct even across the banks, without discarding any leaf for edge-color collisions.

## Nonedge exclusion at the natural scale

The only forbidden sums are the hub-hub 2a+d and the leaf-leaf B_i+B_j−2a. These are affine injective maps of a, with ranges of length ≤2d/12+O(1). An interval of length O(D) meets O(sqrt(D)) squares, uniformly in its starting point. The same holds for the interval enlarged by a margin η≤sqrt(D). Each square excludes at most 2η+2 integer a for any one forbidden form. For k≤2^r, all forbidden forms therefore exclude O(4^r sqrt(D)(η+1)) shifts. Set η=floor(sqrt(D)/(C·4^r)) with an absolute sufficiently large C; then fewer shifts are forbidden than the length ~d/12 of the window. This is one common translation, not a separate adjustment for each leaf.

The largest label is ≤C' D exp(2w). The prime number theorem gives log D~r log r, w=o(r), and consecutive such cap bounds have asymptotically equal logarithm. Thus for all sufficiently large N one can take r=(1−o(1)) log N/log log N; η=N^(1/2−o(1)), and each bank can supply k=2^(r−o(r)) leaves in case all k names are assigned to the same gap. The upper bound ignores all added requirements: each leaf uses a distinct divisor pair of d=b−a, so the [Wigert maximal divisor order, recalled by Nicolas–Robin](https://doi.org/10.4153/CMB-1983-078-5), gives the same constant log 2.

## Exact caps, no order or margin required in this separate table

Table and replay follow; these numbers refer to ordinary induced positive square-sum K_(2,k), not the additional best-order/rainbow/margin requirements. Enumerate square differences first, then all hub labels and independent subsets of their common neighbors, rather than re-testing all possible edges.

| k | smallest cap | hubs |
|---:|---:|:---|
|7|2915|1, 1441|
|8|4488|1, 1441|
|9|6689|35, 2915|
|10|11116|120, 10200|
|11|14764|120, 10200|
|12|23101|3, 20163|
|13|27436|120, 10200|

Each list of positive root squares for a fixed d is already ordered, since its upper root increases. Taking the maximum of the second hub and the final chosen leaf when updating the record is therefore exact. The search cap exceeds every reported minimum. This extends Hardy's first six minima; the scan finds no fourteen-leaf witness at cap 35,000.

```js

function sweep(N){
const limit=2*N-1,M=Math.floor(Math.sqrt(limit)),pairs=Array.from({length:N},()=>[]);
const sq=new Uint8Array(2*N+1);
for(let v=1;v<=M;v++){const vv=v*v;sq[vv]=1;for(let u=2;u<v;u++){const d=vv-u*u;if(d<N)pairs[d].push(u*u);}}
const best=Array(18).fill(N+1),W=[];let good=0;
for(let d=1;d<N;d++){const s=pairs[d];if(s.length<7)continue;
 for(let a=1,b=a+d;b<=N;a++,b++){
  if(sq[a+b])continue;
  const z=s.map(x=>x-a).filter(c=>0<c&&c<=N&&c!==a&&c!==b);
  if(z.length<7)continue;good++;
  const chosen=[];
  function search(j,dep){
   if(dep+z.length-j<7)return;
   for(let i=j;i<z.length;i++){
    const w=z[i];
    if(dep+1+(z.length-i-1)<7)break;
    if(chosen.some(x=>sq[x+w]))continue;
    chosen.push(w);
    const n=Math.max(b,w),k=dep+1;
    if(k>=7&&best[k]>n){best[k]=n;W[k]=[a,b,...chosen];}
    search(i+1,k);chosen.pop();
   }
  }
  search(0,0);
 }
}
return {good,found:best.map((n,k)=>n<=N?[k,n,W[k]]:null).filter(Boolean)};
}
const R=sweep(35000);
if(R.good!==232242||R.found.map(x=>x[1]).join()!=="2915,4488,6689,11116,14764,23101,27436")throw Error("certificate");
console.log(R);

```
