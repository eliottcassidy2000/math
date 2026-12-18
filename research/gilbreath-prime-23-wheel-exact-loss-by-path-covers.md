# Exact seven- and eight-hole losses on the 23-wheel

The [hole path test](https://github.com/eliottcassidy2000/math/blob/b4b30049393d1179961232851dd07b340db2b7ba/research/gilbreath-wheel-hole-path-matching-density-transfer.md) shows when four checkpoint pairs can exhaust the holes. At the three exceptional addresses it also counts the actual lost tuples without enumerating 23^4 choices.

If the hole runs have a total of eight vertices and can be covered by four pairs, each pair must cover two distinct holes and the pairs must partition the holes. The retained graph is a union of even paths. Each even path has exactly one perfect matching, forced by its endpoint. Since at p=23 the named checkpoint pair has a unique start, the total number of ordered lost tuples is exactly 4!=24. This applies to the B-first addresses 13 and 21.

At the A-first address 8 the runs have lengths 5 and 2. The length-two run must use its unique one-pair cover; the length-five run needs three pairs. With vertices 1,…,5, there are four sets of three checkpoint edges covering the path: two use a boundary edge to an occupied site, with the remaining four vertices perfectly matched; two are internal minimum edge covers, using the forced end edges 12 and 45 and one of 23 and 34. No repeated pair can occur at a minimum cover. Therefore exactly 4·4!=96 ordered tuples are lost.

Thus the correction factor relative to dropping prime 23 is 1−96/23^4 for A first at d=8, and 1−24/23^4 for B first at d=13 or 21. At all other addresses it is 1. This count uses the original two-copy core only, and makes no assertion about a three-window realization. The factor-of-four difference is a count of covers of the path left by the wheel, not a consequence of the period alone.

```js
const A=[0,1,3,4,6,9,10],B=[0,3,5,6,8,11,12],p=23;
const mod=x=>(x%p+p)%p;
for(const [T,U,d,want] of [[A,B,8,96],[B,A,13,24],[B,A,21,24]]){
 const E=mod(d+U[6]-T[6]);
 const C=[...T,...U.map(x=>d+x),...U.slice(0,2).map(x=>d+E+x)]
 .reduce((s,x)=>s|(1<<mod(x)),0);
 const V=Array.from({length:p},(_,x)=>(1<<x)|(1<<mod(x+E)));
 let n=0;
 for(const a of V)for(const b of V)for(const c of V)for(const e of V)
  if((C|a|b|c|e)===(1<<p)-1)n++;
 if(n!==want)throw Error([d,n]);
}
```
