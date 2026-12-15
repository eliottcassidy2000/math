# Consecutive-prime twins agree on every fold sign but differ by an edge toll

The raw label wheel, complete comparison signs, gap multiset, and fixed maximum location **jointly** do not determine the Gilbreath height. They nevertheless determine exactly which additional contrast to read in this chamber: last raw gap minus first raw gap. This complements the [actual 250-gap arithmetic guard](https://github.com/eliottcassidy2000/each-problem/commit/39b1698065c220ccdb68221bc8de439fedb160c6) and [bounded-background edge toll argument](https://github.com/eliottcassidy2000/math/blob/ce5daec5895b39e984e21330608f54d54c4b947b/research/ramanujan_gilbreath_dominant_gap_eight_fold_edge_tolls.md).

## Actual consecutive primes

    4754663 4754669 4754677 4754681 4754741 4754779
     557153  557159  557197  557201  557261  557269

Both residue words modulo 30 are (23,29,7,11,11,19). The gap words are (6,8,4,60,38) and (6,38,4,60,8): same gap bag, total span, and unique maximum, in the fourth slot. The complete comparison transcript, with signs of right minus left and the prime-to-gap row automatically positive, is

    +-+- / ++- / +- / -

for **both** windows. Nevertheless the final heights are **32 and 2**, on opposite sides of cap 4.

## Exact cancellation and repair

In this chamber write the gaps as (a,b,c,d,e). Successive rows are

    (b-a, b-c, d-c, d-e)
    (a-c, d-b, e-c)
    (d-b-a+c, d-b-e+c)
    (e-a).

Sufficient strict inequalities for both the word and its b↔e swap to lie in the chamber are 0<c<a<min(b,e) and d>b+e−c. If b≡e mod m then all prefix sums and hence the full raw wheel word modulo m are preserved by the swap. Thus the shared-report collision is a family, not a coincidence, in the unrestricted integer-lift model. For actual consecutive primes only the supplied finite witnesses are asserted.

The three interior gaps cancel identically, including the maximum in the fourth position. With outer labels X₀,X₅ known, the cap decision in this chamber only needs the signed border sum X₁+X₄, since height is X₀+X₅−X₁−X₄. In a parity-correct prime-gap row that sum needs only a threshold comparison, not exact reconstruction. A common residue word gives the height modulo m, but in the actual pair the missing multiple of 30 is exactly what changes the cap. This doesn't force the same chamber or guarantee the cap at other depths.

Archive routes: [Vitali square-sum address differences](https://github.com/eliottcassidy2000/math/commit/0d00dcfe8a470950526bbd80c3f4fd8693260960), [Ferrers singleton descent](https://github.com/eliottcassidy2000/math/commit/a733846cb73d3a677ee129705fa36a20f37a8db6), and the [atlas's collision between a slope and its marked return offset](https://github.com/eliottcassidy2000/math/commit/741fb5105ec7faf5c37d860494f2f44556c5080b). These motivate precisely retaining the surviving contrast before quotienting.

## Standalone replay

```js
const words=[
 [4754663,4754669,4754677,4754681,4754741,4754779],
 [557153,557159,557197,557201,557261,557269]
];
const prime=n=>{if(n<2)return false;for(let k=2;k*k<=n;k++)if(n%k===0)return false;return true};
function inspect(w){
 const p=[];for(let x=w[0];x<=w.at(-1);x++)if(prime(x))p.push(x);
 if(String(p)!==String(w))throw Error("not consecutive");
 let d=w.slice(1).map((x,i)=>x-w[i]);const g=d, signs=[];
 while(d.length>1){
   const v=d.slice(1).map((x,i)=>x-d[i]);
   signs.push(v.map(Math.sign).join(',')); d=v.map(Math.abs);
 }
 return {residues:w.map(x=>x%30),g,signs,height:d[0]};
}
const [u,v]=words.map(inspect);
if(String(u.residues)!==String(v.residues)||String(u.signs)!==String(v.signs)||
   String(u.g.slice().sort((x,y)=>x-y))!==String(v.g.slice().sort((x,y)=>x-y))||
   u.g[3]!==60||v.g[3]!==60||u.height!==32||v.height!==2)throw Error("reports");
console.log(u,v);
```
