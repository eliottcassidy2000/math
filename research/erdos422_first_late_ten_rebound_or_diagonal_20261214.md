# Erdős #422: marked rebound and diagonal equality tests for a late ten

Use the ordinary Hofstadter Q recurrence Q(1)=Q(2)=1, Q(n)=Q(n−Q(n−1))+Q(n−Q(n−2)), on any legally defined prefix. Suppose n>17 is the first later index with Q(n)≤10. Then one of two necessary branches holds:

*This is the one-sided gate; the follow-up below excludes its second branch and sharpens the threshold.*

1. **Rebound.** Some c with 17<c<n−3 has 11≤Q(c)≤15 and Q(c+1)≥19. Moreover Q(n−5) lies between n−11 and n−5 inclusive.
2. **Early addresses.** The ordered parent addresses for Q(n) are (2,16), Q(n)=10, and (c,d)=(14,4),(14,5), or (16,3) are the ordered addresses for Q(n−3). In every such branch Q(n−3)=11, Q(n−13)=n−26, Q(n−12)=n−12, and Q(n−11)=11. Also Q(n−6) is between 11 and 16 inclusive.

This sharpens the study of the 9/10 rebound needed in [Littlewood's first-late-eight gate](https://github.com/eliottcassidy2000/math/commit/4bd6c00178448809b3c5312a4085b03d47e77187) in the specific direction of the **first** late value at most ten. It does not imply that a later 9/10 rebound must itself be a first return, and it does not exclude either branch. It is a necessary finite-prefix statement for [Erdős #422](https://www.erdosproblems.com/422), not eventual legality or escape to infinity.

## Propagate the marked earlier rows

The literal recurrence through 64 is legal and has no Q≤10 at indices 18 through 64. Thus n≥65 and all relevant bounded-backward offsets lie above 17. Write a=n−Q(n−1), b=n−Q(n−2), u=Q(n−3), c=n−3−Q(n−4), d=n−3−Q(n−5), B=Q(c+1), j=n−2−u, and e=a+Q(b−1)−u−1. Legality of the next row gives Q(i)≤i for i<n, so b,d≥2. Both a,b≤17 because their positive contributions sum to at most ten and each later value before n is at least 11.

The shifted rows n−2 and n−1 give Q(j)=n−b−B and Q(j+1)=n−a−Q(b−1). Thus e=(j+1)−Q(j+1)≥0. Enumerate the initial addresses with Q(a)+Q(b)≤10; u is at least 11, and e≥0 gives the finite range 11≤u≤16 and 0≤e≤5. In particular j+2=n−u is later than 17 and earlier than n. The recurrence there is the literal equation Q(j+2)=Q(1+e)+Q(b+B−u)≥11. Hence B≥r+u−b, where r is the first address whose value is at least 11−Q(1+e). All thresholds used to find r are attained in the checked prefix.

If c≤17, additionally require Q(c)≤u−1 and B=Q(c+1). The replay leaves only (a,b,u)=(2,16,11). In that case both Q(c),Q(d)≤10 from their positive sum, so both c,d≤17. Evaluate the third-predecessor sum and the earlier row exactly. This leaves the three recorded pairs and B=10 for all of them. The diagonal packet follows by substitution into j,j+1,j+2. To bound Q(n−6), use row n−4: its first lookup is d−1, and its second k=n−4−Q(n−6) satisfies Q(k)=n−3−c−Q(d−1). Since Q(k)≤k, Q(n−6)≤c+Q(d−1)−1≤16; the first-return assumption supplies 11.

If c>17, Q(c)≥11 and the positive contribution Q(d) forces u≥12 and Q(c)≤u−1≤15. The finite range with u≥12 gives B≥19 in every case. Then Q(d)=u−Q(c)≤5, so d≤8 by the prefix and the first-return assumption; d≥2 already. Consequently Q(n−5)=n−3−d has the claimed range.

## Exact replay

```js
const Q=[0,1,1];
for(let i=3;i<=64;i++){
  const a=i-Q[i-1], b=i-Q[i-2];
  if(Math.min(a,b)<1||Math.max(a,b)>=i)throw Error("legality");
  Q[i]=Q[a]+Q[b];
}
if(Q.slice(18).some(x=>x<=10))throw Error("early return");
const low=new Set(), moving=[];
for(let a=1;a<=17;a++)for(let b=2;b<=17;b++)if(Q[a]+Q[b]<=10)
for(let u=11;u<=a+Q[b-1]-1;u++){
  const e=a+Q[b-1]-u-1;
  if(u>16||e>5)throw Error("range");
  const r=Q.findIndex(x=>x>=11-Q[1+e]);
  if(r<=0)throw Error("address");
  if(u>=12)moving.push(r+u-b);
  for(let c=1;c<=17;c++)if(Q[c+1]>=r+u-b&&Q[c]<=u-1){
    low.add([a,b,u].join(","));
  }
}
if([...low].join(";")!=="2,16,11"||Math.min(...moving)!==19)throw Error("fork");
const words=[];
for(let c=1;c<=17;c++)for(let d=2;d<=17;d++)if(Q[c]+Q[d]===11){
  const B=Q[c+1], addr=16+B-11;
  if(addr<1||Q[1]+Q[addr]<11)continue;
  words.push([c,d,B]);
}
if(JSON.stringify(words)!=="[[14,4,10],[14,5,10],[16,3,10]]")throw Error("packet");
```

Three historical draws: [March Lucas–Lehmer as a nested recurrence](https://github.com/eliottcassidy2000/math/commit/edfcad56b62b57691d62e931eae8f612866be5cd) suggests lifting states before substitution, not transferring its divisibility. [July literal two-drift addresses](https://github.com/eliottcassidy2000/math/commit/b387c9329778069abd3794d4fba76da3eef96e6e) suggests splitting exact addresses from the unbounded branch rather than closing both by a heuristic. [November cyclic-join real-part identity](https://github.com/eliottcassidy2000/math/commit/f846ff7f808672fc01542e4dfdc82a4f86ebdbfe) suggests retaining the orientation of the two inputs; its arithmetic does not apply to Q.

## Follow-up: the two-sided read removes the early branch and marks equality

[Littlewood's two-sided gate](https://github.com/eliottcassidy2000/math/commit/8f3f741681a72455623c8c15f555a2fabe5f1192), obtained concurrently, adds the recurrence at j+1. With D=j−Q(j), v=Q(j−1) and k=j+1−v, it gives
```
k−Q(k) = e+Q(D+1)−v ≥0.
```
Thus the early packet above (D=13,e=0) is impossible: it would require 11≤v≤Q(14)=8. Littlewood strengthens the earlier rebound lower bound 19 to 23 for threshold 10. The n−5 band from the first part stays valid, since every viable case is the rebound branch.

At the smallest surviving rebound successor for thresholds 8, 9, and 10, the same identity forces an extra diagonal or one-below-diagonal row. These are conditional on reaching precisely the indicated successor, not an unconditional improvement in the bound. Under the corresponding first-return assumptions, the exact possible records (left side guarded by the ordinary prefix through 128) are:
```
threshold  successor  a  b  u  D  e   possible v    forced Q(k)
   8          20     11  3 10 11  1       9         Q(n−20)=n−20
   9          19     11  5 11 11  2      10         Q(n−22)=n−22
  10          23      8  8 12 17  0      11         Q(n−24)=n−24
  10          23     16  2 12 11  4      11         Q(n−24)=n−25
  10          23     16  2 12 11  4      12         Q(n−25)=n−25
```
For each h,T,B in {(8,14,20),(9,16,19),(10,17,23)}, take legal a,b through T with Q(a)+Q(b)≤h, b≥2, and h+2≤u≤a+Q(b−1)−1. For this calculation c>T and Q(c)+Q(d)=u force the lower bound h+2. Compute e and D=b+B−u−2. Keep D≥0, Q(1+e)+Q(D+2)>h and e+Q(D+1)>h. The remaining v are exactly the integers from h+1 through e+Q(D+1) as far as this necessary test is concerned. Substitution in k−Q(k) proves the table. The table supplies target rows to test in any further attempt to rule out equality.
