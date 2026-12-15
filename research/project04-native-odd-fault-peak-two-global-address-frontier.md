# Complete peak-two address frontier for odd whole-read distance

Combine the [three-distance frontier](https://github.com/eliottcassidy2000/math/blob/32232493c706269b896bcf870bc6fd7d8d7ed504/research/project04-distance-three-native-peak-two-all-orders.md) with the [dense-order and all-g≥6 odd-distance construction](https://github.com/eliottcassidy2000/math/blob/f021b83f4fa21e29e18649f8cbc0cde4cfaa2c95/research/project04-native-odd-fault-optimal-addresses-dense-orders.md). The remaining small inventories can be classified for **every odd h≥3**. Read addresses may repeat a pair function, but the addresses themselves are named and fault independently. Peak rank at most 2d is enforced throughout, over the original DVR.

For odd h≥5, the exact minimum address count is
```
g      minimum at peak 2d
1      h
2      ceil(3h/2)
3      ceil(9h/5)
4      ceil(11h/5)
5      ceil(5h/2) + [h≡3 mod 4]
≥6     ceil(hg/2)
```
Every entry can attain total rank hgd. Address lower bounds allow a larger total rank. For h=3 use the separate exact table already linked (the formulas for g=1,…,5 above apply to h=3 too).

As in the earlier proof, each informative peak-two read is one singleton or one native pair: a higher-rank tagged singleton is equivalent to the single native read at its address, and duplicating a factor at one address is equivalent to a singleton. The signed difference criterion is support cut plus internal equal-sign reads plus active singleton reads. Let P be total pair multiplicity and S total singleton multiplicity.

## Two and three names

For g=2, both factors together need 2h incidences and their opposite-sign difference is visible only at singletons. Thus 2P+S≥2h and S≥h, which give P+S≥ceil(3h/2). Pair floor(h/2) times and put the remaining incidences in singletons at each endpoint.

For g=3, take the three full-support signings in which exactly one sign differs. In each signing a different pair is the only potentially visible pair, with all S singletons visible. Thus P+3S≥3h, while 2P+S≥3h by incidence. Combine the latter with weight 2/5, the former with weight 1/5, to obtain P+S≥ceil(9h/5). For equality choose P=floor(6h/5) and balance the three pair multiplicities to within one. Set singleton counts to bring each factor's incidence to h; all are nonnegative, since each pair weight is ≤floor(h/2). For any two-name support its cut plus singletons is at least 2h−2floor(h/2)≥h. Full support sees at least 3h−2P+floor(P/3)≥h by 2P−floor(P/3)=ceil(5P/3)≤2h. Single supports are exactly h.

## Four names

The three balanced 2-versus-2 full signings each see a different pair matching, partitioning the six edge types. Hence P+3S≥3h. Combined as above with 2P+S≥4h, this gives ceil(11h/5). The following five bases cover odd h by period ten. Pair order is 01,02,03,12,13,23.
```
h    pair multiplicities      singleton multiplicities
3    1,1,1,1,1,0              0,0,1,1
5    2,2,1,2,1,1              0,0,0,2
7    2,2,2,2,2,2              1,1,1,1
9    3,3,3,3,2,2              0,1,1,2
11   4,3,3,3,3,3              1,1,2,2
```
Each base has incidence h and is checked by the signed-support test (eighty nonzero ternary vectors). To increase h by ten, add three copies of every K₄ pair and one singleton per vertex. This degree-ten layer detects ten for singleton supports, at least fourteen for a two-vertex support, at least twelve for three vertices and at least ten for full support (two unavoidable monochromatic edges per K₄ plus four singletons). Its 22 addresses give precisely the increment of ceil(11h/5).
```js
const Q=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const T=[[3,[1,1,1,1,1,0],[0,0,1,1]],[5,[2,2,1,2,1,1],[0,0,0,2]],
[7,[2,2,2,2,2,2],[1,1,1,1]],[9,[3,3,3,3,2,2],[0,1,1,2]],
[11,[4,3,3,3,3,3],[1,1,2,2]]];
for(const [h,E,S] of T){
 if(E.concat(S).reduce((a,b)=>a+b,0)!==Math.ceil(11*h/5))throw Error('count');
 for(let i=0;i<4;i++)if(S[i]+E.reduce((v,e,j)=>v+(Q[j].includes(i)?e:0),0)!==h)throw Error('rank');
 for(let x=1;x<81;x++){
  let y=x,z=[];for(let i=0;i<4;i++){z.push([0,1,-1][y%3]);y=Math.floor(y/3);}
  let d=S.reduce((r,s,i)=>r+(z[i]?s:0),0)
        +E.reduce((r,e,j)=>r+(z[Q[j][0]]+z[Q[j][1]]?e:0),0);
  if(d<h)throw Error([h,z,d]);
 }
}
```

## Five names: an exact parity defect

Let h=4b+3 and suppose there are only ceil(5h/2) addresses. Since all five names need h incidences, the only cases after removing any redundancy are one singleton and all incidences h, or no singleton and one vertex of incidence h+1. In the first case designate the singleton vertex. Then P=10b+7. In a full signing with minority pair ij the visible pair count is P−deg(i)−deg(j)+2p_ij, taking degrees in the pair graph, and we also see the singleton. For a pair excluding the singleton vertex this forces p_ij≥b+1. For a pair including it this forces p_ij≥b. Every nonsingleton vertex therefore reaches its degree h already at these lower bounds, so all these inequalities must be equalities. But the singleton vertex would then have degree 4b rather than its required 4b+2. In the all-paired case P=10b+8; the same minority-pair test forces p_ij≥b+1 regardless of whether the pair contains the degree-h+1 vertex. An ordinary vertex would then have at least 4b+4 incidences, impossible. Thus one extra address is necessary.

For h=4b+3 use b copies of K₅ (degree and signed distance four) and the already verified distance-three, nine-address five-name bank. This gives total incidence h per name and exactly 10b+9 addresses, attaining the bound. For h=4b+1≥5, begin with K₅, add one matching on four vertices and a singleton at the fifth. K₅ already guarantees distance four; any one-vertex support gets an extra detection from its new matching edge or singleton, and a full support gets its singleton. A proper support of size two or three has at least six K₅ crossings; size four has four crossings and at least two internal monochromatic edges in K₄. Thus the base attains distance five at incidence five and thirteen addresses. Add b−1 copies of K₅ to obtain the formula.

The small exceptions are therefore genuine signed-read constraints, not just uncaught graph-construction defects. The conclusions are about returned Newton histogram words and exact finite fault budgets only.
