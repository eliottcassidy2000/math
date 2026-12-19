# An untouched prime-window cooling alias with just one hidden mod-4 lift

Littlewood's [untouched prime-window parity alias](https://github.com/eliottcassidy2000/math/blob/2442103b9cfc03285d99d745de1b37faa0f72368/research/littlewood-gilbreath-untouched-window-cooling-alias.md) and Hardy's [one-site mod-4 alias with omissions](https://github.com/eliottcassidy2000/math/blob/d532a3906adbe6b6664485d30ebca8f353c6f126/research/hardy-gilbreath-one-site-mod4-cooling-alias.md) have a common strengthening. Take 15 half-gaps from the genuine local windows ending at 509413 and 1479193. Up through depth 14 the full old fronts differ at just depth 1, height 8 versus 4. They have identical labels mod 4, hot masks and maximum 10, and equal starting heights. Both next actual prime gaps have half-gap 2, and both appended maxima are 8. At depth 2 the two comparisons are |8−8|=0 versus |8−4|=4. The latter front cools at depth 3 instead, since |4−3|=1. This does not claim equality of the second exact reads (unlike one Littlewood example), nor of the anchored fronts. Their next old difference is at depth 15.

Here depth d>=1 cools if the old height at d is at least 2 and the new height at d is at most 1. This is Littlewood's same-depth convention; it differs from Hardy's comparison of the old input at d−1 with the new output at d. For this example the first *fold* cooling indices in Hardy's convention are 1 and 2, respectively, so the alias holds under both conventions.

To connect to the [staircase survival card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md), the missing bit is an integer comparison at a known address, not the address. The [disjoint triangle card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-disjoint-triangles-odd-phase-colors.md) separates a local footprint from the full covering wall; this certificate is local. The [prime tags card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-prime-tags-and-all-subset-obstruction.md) supplies a conceptual remedy, to mark the difference in actual height even when the residue color agrees, but does not imply an all-prime bound.

## Replay by trial division

```js
function prime(p) {
  for(let d=2;d*d<=p;d++) if(p%d===0)return false;
  return p>=2;
}
function check(e) {
  const p=[e];
  for(let k=e-2;p.length<17;k-=2)if(prime(k))p.unshift(k);
  let next=e+2;while(!prime(next))next+=2;
  let row=p.slice(1).map((v,i)=>(v-p[i])/2),a=[];
  while(row.length){
    a.push(row.at(-1));
    row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));
  }
  const h=(next-e)/2,b=[h];
  for(const v of a)b.push(Math.abs(b.at(-1)-v));
  return {a,b,h,c:a.findIndex((v,i)=>i>0&&v>=2&&b[i]<=1),
    fold:a.findIndex((v,i)=>v>=2&&b[i+1]<=1)};
}
const A=check(509413),B=check(1479193);
const differences=A.a.flatMap((v,i)=>v===B.a[i]?[]:[[i,v,B.a[i]]]);
if(differences.slice(0,2).join()!=="1,8,4,15,0,1"||
   A.h!==2||B.h!==2||A.c!==2||B.c!==3||A.fold!==1||B.fold!==2||
   [A,B].some(({a,b})=>Math.max(...a.slice(0,15))!==10||
                         Math.max(...b.slice(0,15))!==8)||
   A.a.slice(0,15).some((v,i)=>v%4!==B.a[i]%4||(v>=2)!==(B.a[i]>=2)))
  throw Error("alias failed");
```

The consecutive-prime condition is verified within both windows, without deleted primes. Neither window begins at prime 2, and the witness does not show failure at the original wall.
