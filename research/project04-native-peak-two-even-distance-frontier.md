# Even-distance native Newton addresses: exact small inventories

The [odd-distance frontier](https://github.com/eliottcassidy2000/math/blob/0d5579d898e1acd7f5c40fa8ef6914582b0598e2/research/project04-native-odd-fault-peak-two-global-address-frontier.md) leaves even h. The exact formulas for g=1,2,3,4,5 and even h≥2 are
```
h,  3h/2,  ceil(9h/5),  ceil(11h/5),  5h/2 + [h≡2 mod 4].
```
All attain total native rank hgd and peak at most 2d. As before a read is a native singleton or pair, with independently faulted addresses; its signed distance is the count of nonzero singleton or pair sums. The lower bounds allow extra total rank.

For g≤3 the incidence and balanced sign tests in the odd-distance proof work unchanged. In particular the three-name construction balances P=floor(6h/5) pair copies, with singletons filling each incidence to h; each individual pair multiplicity is at most floor(h/2) for all h≥2. For four names the old lower bound and degree-ten layer also work for even h. These five bases, in pair order 01,02,03,12,13,23, supply all even residue classes:
```
h    pairs             singletons
2    0,0,1,1,0,1       1,1,0,0
4    1,1,1,1,1,2       1,1,0,0
6    0,1,2,3,2,2       3,1,0,0
8    1,2,2,3,3,3       3,1,0,0
10   2,2,2,4,4,4       4,0,0,0
```
Append the old ten-distance layer (three copies of every pair and one singleton per name) to increase h by ten. It uses 22 addresses and preserves the exact ceiling formula. The bases are certified below.

For five names, K5 has incidence and signed distance four. Thus repeated K5 is optimal for h divisible by four. Let h=4b+2. Attaining the incidence lower bound 5h/2 would force an all-paired bank, with incidence h at every name. In a full signing with minority pair ij the number of visible reports is 5h/2−2h+2p_ij=h/2+2p_ij. Distance h therefore forces p_ij≥ceil(h/4)=b+1 for every pair. Every name would then have incidence at least 4b+4, a contradiction. For the matching upper bound at h=2 use the five edges of C5 and one singleton at a selected vertex, then delete either cycle edge incident to the selected vertex and instead use a singleton at its other endpoint. Equivalently use a four-edge path on five names and one singleton at each endpoint. Proper nonempty support has at least two detections (crossings, counting the two fixed-zero exterior neighbors); full support has both singleton detections. It has incidence two and six addresses. Add b copies of K5.

For g≥6 the odd-distance bank at h−1≥5 gives an upper bound within O(g) of the trivial incidence bound, but it does not by itself close every even-distance dense order. The results asserted here are the five small inventories.

```js
const Q=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const T=[[2,[0,0,1,1,0,1],[1,1,0,0]],[4,[1,1,1,1,1,2],[1,1,0,0]],
[6,[0,1,2,3,2,2],[3,1,0,0]],[8,[1,2,2,3,3,3],[3,1,0,0]],
[10,[2,2,2,4,4,4],[4,0,0,0]]];
for(const [h,E,S] of T){
 if([...E,...S].reduce((a,b)=>a+b,0)!==Math.ceil(11*h/5))throw Error(h);
 for(let i=0;i<4;i++)if(S[i]+E.reduce((a,e,j)=>a+e*Q[j].includes(i),0)!==h)throw Error(h);
 for(let x=1;x<81;x++){
  let z=[],y=x;for(let i=0;i<4;i++){z.push([0,1,-1][y%3]);y=Math.floor(y/3);}
  if(S.reduce((a,v,i)=>a+(z[i]?v:0),0)+E.reduce((a,v,i)=>a+(z[Q[i][0]]+z[Q[i][1]]?v:0),0)<h)throw Error([h,z]);
 }
}
```
