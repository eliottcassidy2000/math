# A 26-lane all-eight bank cannot have a five-name lane

This strengthens the [six-name obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/e002788f34bf8d5bb994b3af2b5196fb6bf615da/abstract-concepts/elliptic-five-erasure-all-eight-no-six-load.md): any 26-lane five-erasure bank in the remaining all-eight profile has **column load at most four**. The unrestricted optimum is still 26 or 27.

## A five-name lane forces a complete graph of pairs

Suppose one lane contains five named rows H, and write B for the four other named rows. Each pair of named rows meets at most twice by the minimum-six outside test. Erase the common lane from H. The remaining 35 incidences on 25 lanes force at least ten pair intersections, by binom(c,2)≥c−1. The ten pairs of H can each meet at most once away from their common lane. Equality forces every remaining lane to contain one or two H names, exactly one lane for each pair of H names, and three private lanes per H name. Thus the entire H restriction is fixed.

Each B row uses at most two of the ten H-pair lanes, since its eight positions contribute 8+t cross intersections with H and those intersections total at most ten. It must use at least one. Indeed, the XOR c of H has support the common lane plus the 15 private lanes. If a B row X used no pair lane, c+X would have weight eight and meet each named H row in 4−s_i, where s_i is the number of private sites of H_i in X. The outside-distance conditions would require all s_i≥2, impossible for X of weight eight.

For one chosen pair lane, the same c+X test forces each of its endpoints to have a private site in X. Combining this with pair intersections at most two and the weight-eight condition gives private counts (1,1,1,2,2), with the two pair endpoints among the ones. For two chosen pair lanes, the private counts are forced by saturation: each H name receives 2 minus its degree in the pair graph. Thus there are only three first-row types: one pair, two adjacent pairs, two disjoint pairs. The replay keeps three singleton configurations in the first type instead of permuting the remaining H names, giving five representatives altogether.

## Complete extension check

The four B rows together need at least five total H-pair incidences: if t is their total there, their 32−t incidences on the 15 private lanes force at least 17−t pair intersections among B, whose budget is 12. Candidate B rows first pass every named split-side test in span(H,X). Grow without imposing any raw mask ordering, and check all new words against all earlier named rows and all earlier words against the new row. Private lanes in one H group with identical chosen B signatures can still be permuted, so give the new ones to the earliest such sites. A signature block cannot have more than 2 to the power of the number of remaining B rows distinct completions. This preserves every possible bank and rejects inevitable duplicate columns early. The exhaustive result is **5, 123, 98, 0** surviving prefixes with one through four B rows.

```js
function replay(){
const wt=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;};
const H=[1,1,1,1,1],pairs=[];for(let j=0;j<15;j++)H[Math.floor(j/3)]|=1<<(j+1);for(let a=0;a<5;a++)for(let b=a+1;b<5;b++){const k=pairs.length;H[a]|=1<<(16+k);H[b]|=1<<(16+k);pairs.push([a,b]);}
const W=[0];for(const r of H)W.push(...W.map(x=>x^r));
function ok(B,W,rows){for(const w of W)if(w&&wt(w&~B)<6)return false;for(const w of W){const x=w^B;if(!x)return false;for(const r of rows)if(wt(x&~r)<6)return false;}return true;}
const C=[];for(let t=1;t<=2;t++)for(let s=1;s<1024;s++)if(wt(s)===t)for(let v=1;v<32768;v++)if(wt(v)===8-t){const x=(s<<16)|(v<<1);if(H.some(r=>wt(r&x)>2)||!ok(x,W,H))continue;C.push(x);}
const first=[93330,91538,77202,224400,8479890];if(!first.every(x=>C.includes(x)))throw Error("first representatives");
const visits=Array(5).fill(0), by=[];let sol;
function go(R,B,A4,t){
 const depth=R.length;visits[depth]++;
 if(depth===4){sol=R;return;}
 const blocks=[];for(let j=0;j<5;j++){const M=new Map;for(let i=1+3*j;i<=3+3*j;i++){const k=R.reduce((s,x,l)=>s|((x>>i&1)<<l),0);if(!M.has(k))M.set(k,[]);M.get(k).push(i);}blocks.push(...M.values());}
 for(const x of A4){
  const s=wt(x>>>16);if(t+s+2*(3-depth)<5)continue;
  if(blocks.some(L=>{let p=0;for(let j of L){const b=x>>j&1;if(b&&p)return true;if(!b)p=1;}const n=L.filter(j=>x>>j&1).length;return Math.max(n,L.length-n)>1<<(3-depth);} ))continue;
  if(!ok(x,B,H.concat(R)))continue;
  go(R.concat(x),B.concat(B.map(w=>w^x)),A4.filter(y=>wt(y&x)<=2),t+s);
 }
}
for(const f of first){const v=visits.slice();go([f],W.concat(W.map(x=>x^f)),C.filter(x=>wt(x&f)<=2),wt(f>>>16));by.push(visits.map((z,i)=>z-v[i]));}
return {first,by,visits,C:C.length,sol};
}
const z=replay();
if(z.sol || z.C!==13365 || String(z.visits)!=="0,5,123,98,0")throw Error("census");
console.log(z);
```

The [March tiling-class matching structure](https://github.com/eliottcassidy2000/math/commit/ad6f04e0c9cd8b2c7d8d5844c79b4ae22b975c6e) motivates retaining paired versus private sites; [four-point affine-mask recovery](https://github.com/eliottcassidy2000/math/commit/89db6df1b6c161b841c6693e473ea7188581ffb8) motivates testing named XORs rather than totals; and the [QR inside-signature technique](https://github.com/eliottcassidy2000/math/blob/ea3d602e67cbd3cd54fb3dffea2d0ef12dedc1aa/research/elliptic-four-erasure-23-qr-residual-pivot-orbits.md) supplies the safe symmetry reduction. This is finite trace-bank identifiability, not a BSD result.
