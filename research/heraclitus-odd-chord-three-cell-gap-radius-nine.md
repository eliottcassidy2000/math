# Three first-layer cells: a radius-nine carry

[Hardy's pair law](https://github.com/eliottcassidy2000/math/blob/a279451a2dd2be9234092145dea76aa5820b330f/research/hardy-chord-first-layer-exchanges-hamilton-gap-two.md) and the [odd two-cell bound](https://github.com/eliottcassidy2000/math/blob/84329dd5f794e7e3585e026c811dd6a7279aeb95/research/heraclitus-odd-chord-first-layer-two-cell-gap-fourteen.md) leave open whether a third first-layer cell can bridge the odd-radius gap. **At radius 9 it can:** the boards with offsets `(-3,-2,1)` and `(-3,0,2)` give **36,409 and 36,411** paths. This uses only three first-layer additions, unlike the [seven-cell odd-radius collar](https://github.com/eliottcassidy2000/math/blob/7d1daadb756fee0f1d10be498a87f839fc0fa468/research/littlewood-chord-arc-same-area-exchange-two-hamilton-paths.md).

## Exact mechanism

Let R=2r+1 and use offsets from row r+1. With s(u)=4^(r+u)+4^(r−u), an added cell costs (s(u)−2)/3, and a row pair at distance d costs I(d), with I(1)=2 and I(d)=4^(d−1) otherwise. There is no cubic interaction. All offsets in the example are eligible for r≥4.

The two triples have singleton-charge difference (s(1)−s(0))/3 = 3·4^(r−1). Their distances are (1,3,4) and (2,3,5), so their pair totals are 82 and 276. Consequently their signed path-count difference is exactly 3·4^(r−1)−194, which is −2 at r=4 and is already +574 at r=5. The base chord at R=9 has 29,133 paths. This is a cancellation between singleton and pair weights, not a small hook charge.

## Three cells with unchanged singleton profile

At every odd R≥7, if the absolute-offset multiset must stay unchanged, the sharp minimum nonzero difference remains **14**; within a fixed profile the count identifies the board up to transposition.

* A repeated absolute offset uses both reflected cells, fixing the remaining cell up to transpose. If there is a zero and two distinct positive absolute offsets, compare the same-side and opposite-side placements. Interactions with zero do not change, and the moving pair gives I(a+b)−I(a−b)≥14, with equality at (a,b)=(2,1).
* For a>b>c>0 the four placements up to global transpose are S=(a,b,c), B=(a,b,−c), C=(a,−b,c), A=(a,−b,−c). Let T be the sum of the three I interactions. Then T(B)−T(S) is the sum of I(a+c)−I(a−c) and I(b+c)−I(b−c), each at least 14. T(C)−T(B) is I(a+b)−I(a+c)+I(a−c)−I(a−b), at least 192 since a+c≥4 and b>c. Finally T(A)−T(C) equals [I(a+c)−I(b+c)]−[I(a−c)−I(b−c)]. This is a sum of a−b differences D(n+2c)−D(n) for n≥1, where D(n)=I(n+1)−I(n). Each is at least D(3)−D(1)=46: D(1)=2 and D(n)=3·4^(n−1) for n≥2. Thus all four are distinct and none creates a closer pair.

## Finite check and open boundary

The replay counts all three-cell choices at odd R=7 through 121 (4,176,609 boards before quotienting by transpose). Every count determines the board up to transpose in that range. The minimum gap is 14 at every tested radius other than 9, where it is 2. The all-radius cross-profile lower bound is **not** claimed. Neither the exceptional pair nor this sharp orientation result proves Chan–Pak value coverage.

```js
function scan(r){
 const pow=Array.from({length:2*r+2},(_,i)=>4n**BigInt(i));
 const I=d=>d===1?2n:pow[d-1];
 const S=x=>pow[r+x]+pow[r-x];
 const H0=pow[2*r+1]+6n*BigInt(2*r+1)-1n;
 const a=[];
 for(let x=1-r;x<r;x++)for(let y=x+1;y<r;y++)for(let z=y+1;z<r;z++){
  if(x+z>0||x+z===0&&y>0)continue;
  a.push([(S(x)+S(y)+S(z)-6n)/3n+I(y-x)+I(z-y)+I(z-x)+H0/9n,[x,y,z]]);
 }
 a.sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);
 let min=null,example=[],ties=0;
 for(let i=1;i<a.length;i++){
 const d=a[i][0]-a[i-1][0];
 if(!d){ties++;continue;}
 if(min===null||d<min){min=d;example=a.slice(i-1,i+1);}
 }
 return {min,example,ties};
}
let checked=0;
for(let r=3;r<=60;r++){
 const {min,ties}=scan(r);
 if(min!==(r===4?2n:14n)||ties)throw Error(r);
 checked+=(2*r-1)*(2*r-2)*(2*r-3)/6;
}
if(checked!==4176609)throw Error(checked);
```
