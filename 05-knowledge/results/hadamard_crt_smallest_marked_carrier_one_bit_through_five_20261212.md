# Choose the smallest nonempty carrier on a marked CRT edge

[The three-point row inverse](https://github.com/eliottcassidy2000/math/blob/4a5acd24e28a0d29ef87d013196ab82c1930e335/05-knowledge/results/riemann_crt_overlap_three_single_row_two_candidates_20261212.md) works even when the original overlap is large. On the **same** marked nonzero shift h, view the binary pairs (1_B(x),1_B(x+h)) as four cells. Given the pair profile and one full marked row, choose any nonempty cell of minimum size. If its size is at most five, the bank is determined up to at most **two translation classes**, at every odd prime. If its size is one or two, the bank is unique. An optional extra raw triple count, chosen from the surviving pair of candidates, finishes the inverse.

This makes the relevant bound
```
 min positive { |B|−I_B(h), I_B(h), p−2|B|+I_B(h) },
```
rather than the size of the overlap alone. For instance a bank that has only a few consecutive runs in the h-order gets a short inverse regardless of its density, because |B|−I_B(h) is the number of runs. If all four cells are nonempty at p≤23, the smallest has size at most five; if some cells are empty the bound still applies when a remaining nonempty cell is that small.

## How to recover the carrier reads

Write m=|B|, T(h,k)=|B∩(B−h)∩(B−k)|. The 11 carrier gives the original row. The 10 carrier (E=B\setminus(B-h)) gives the crossed row I_B(k)−T(h,k), known from the same inputs. The 01 carrier is a translate of the lower endpoint carrier of the complement; it has the same size as 10 so need not be chosen separately. For the 00 carrier work with Bᶜ and derive its entire marked row by inclusion–exclusion:
```
 I_(Bᶜ)(k)=p−2m+I_B(k),
 T_(Bᶜ)(h,k)=p−3m+I_B(h)+I_B(k)+I_B(k−h)−T(h,k).
```
Complement the reconstructed candidate at the end. In each case the data give the cross-spectrum of a physical carrier and the bank (or its complement). Square its magnitude and divide by the nonzero bank spectrum magnitude to get the carrier's pair law. Each proposed translated carrier shape determines at most one bank by exact Fourier division, and filtering tests that the carrier is the one specified by the physical edge. For one or two points the carrier is self-converse under reflection and translation, giving a single candidate.

For three points use Riemann's oriented-difference argument. For four points, [Rosenblatt's classification](https://doi.org/10.1007/BF01212402) has two nontrivial families, one requiring a modulus divisible by 4 and one by 13; only p=13 is exceptional here. For five points, [Erickson–Jones, Theorem 4.1](https://arxiv.org/html/2412.08997v2#S4.Thmtheoremx1), gives nontrivial families only at multiples of 2,5,6,8 or 20, so at an odd prime a proper five-point carrier has no exceptional class. Thus outside p=13 all sizes three through five have a single carrier up to reflection and translation. At p=13 an exact circular census below checks **every** nonempty proper bank at h=1, not only small overlaps, and no pair-profile/row fiber has more than two translation orbits. Scaling h to 1 makes that exhaustive for all nonzero h. Two inequivalent candidates cannot share every triple count: the nonvanishing Fourier bispectrum would give a phase ratio that is a character, hence just translation. This proves the claimed one additional adaptive query.

## Exact exceptional-prime replay

```js
function census(p,minHits=3,maxHits=5){
 const lim=1<<p, mask=lim-1;
 const rot=(x,h)=>((x>>>h)|(x<<(p-h)))&mask;
 const pc=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return (((x+(x>>>4))&0xf0f0f0f)*0x1010101)>>>24}
 const H=new Map;
 for(let B=1;B<mask;B++){
  if(!(B&1))continue;
  let good=true;for(let r=1;r<p&&good;r++)if(B&(1<<r))good=rot(B,r)>=B;
  if(!good)continue;
  const A=B&rot(B,1),h=pc(A);if(h<minHits||h>maxHits)continue;
  const pairs=Array.from({length:(p+1)/2},(_,i)=>pc(B&rot(B,i))).join(",");
  const row=Array.from({length:p},(_,i)=>pc(A&rot(B,i))).join(",");
  const key=[h,pairs,row].join(":");if(!H.has(key))H.set(key,[]);H.get(key).push(B);
 }
 const stats={},examples={};for(const [key,list] of H){
  let h=key.split(":")[0],n=list.length;stats[h]??={};stats[h][n]=(stats[h][n]??0)+1;
  if(n>1&&(!examples[h]||n>examples[h].length))examples[h]=list.map(b=>Array.from({length:p},(_,i)=>i).filter(i=>b>>i&1));
 }
 return {p,stats,examples};
}
const r=census(13,0,12);if(Object.values(r.stats).some(h=>Object.keys(h).some(n=>+n>2)))throw Error("13");
console.log(r.stats);
```
