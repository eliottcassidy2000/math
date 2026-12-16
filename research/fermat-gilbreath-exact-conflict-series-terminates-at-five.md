# The mixed-packet wheel conflict expansion stops exactly at five

The [connected-motif expansion](https://github.com/eliottcassidy2000/math/blob/9bd2529ff679724dd6dcf804707207b6a563529c/research/ramanujan-gilbreath-wheel-train-conflict-expansion-through-four.md) computes the screened optimum through four vertices with a fifth-order remainder. It in fact **terminates**, with no error term. At sieve bound 13 every conflict component has at most six vertices, and at bound 17 it has at most five. Both limits are exact. At 11, a component can have twelve vertices, but not thirteen.

For any wheel bound y≥17 the optimal mean half-stride T_y obeys the exact formula

    15/T_y = A_1(y) − A_2(y) + A_3(y) − A_4(y) + A_5(y),

where A_k(y) sums product_{5<p≤y}(1−|S mod p|/p) over the admissible k-vertex connected normalized motifs, and S is their union of half-offset marks. Only **64** motifs total are needed: 2 singles, 12 pairs, 27 triples, 19 quadruples, 4 quintuples. The quintuples have 30, 30, 32, 30 marks. This is the screened wheel, not actual consecutive prime trains.

## Structural reason every coefficient just alternates

A type-3 start h claims interval [h,h+60). A type-6 start claims [h−3,h+72). On the allowed lanes h=0 or 3 mod 15, both left and right endpoints are nondecreasing as starts increase. Intersections are exactly the earlier pair-cutoff conflicts. Thus this is a proper interval ordering, with weak ties allowed. In this ordering a sorted subset is connected iff every consecutive pair of its members intersects: if one consecutive pair is disjoint, no edge crosses that gap.

For any induced board, let g(v) be the alternating signed sum of nonempty connected subsets ending at v, with sign (-1)^(size−1). Appending v to a connected subset is possible exactly when its last vertex is an earlier neighbor. Therefore g(v)=1−sum(g(u) over earlier neighbors u of v). Earlier neighbors form a suffix of the preceding vertices because the right endpoints are sorted. Let F(v) be the prefix sum of g. We get F(v)=1+F(k), where k is the last earlier nonneighbor of v (or the empty prefix). This is also the exact independent-set recurrence: a maximum independent set of the prefix can always end at v by replacing its last element, since left endpoints are nondecreasing. Its other vertices are then in the prefix through k. So the alternating connected count is exactly the maximum independent-set size. Unlike a generic graph expansion, this needs no separate weight computation at fourth, fifth, or later orders.

## Why the series terminates

Starting from each type at zero, append only a later compatible-lane start adjacent to the current suffix; test all marked offsets at every selected sieve prime. Forbidden residues persist under adding marks, so no pruning loses a valid larger motif. At bound 13 the census is (2,12,28,22,9,2,0), and at 17 it is (2,12,27,19,4,0). Thus every larger connected motif is impossible (its sorted initial prefix is connected). At 17 all listed motifs also pass larger primes through their mark counts; beyond that a prime cannot be obstructed by a smaller set. A direct scan at 13 exhibits a gap of at least 75, giving a periodic cut that remains a gap at every larger wheel. Thus no cyclic-component correction is needed. CRT gives the exact frequency of each normalized motif as its product divided by 15. The long-line mean is period divided by maximal retained count.

At bounds 13 and 17 the exact counts are 139 of period 15015 and 1748 of period 255255 respectively, matching independent greedy interval packing. At bound 17, the signed contributions are 2490−953+263−60+8=1748. The exact 13 result recovers the [139-state value](https://github.com/eliottcassidy2000/math/blob/bb828fadbd7ffc25cc2ace231280419c008c051e/research/gilbreath-mixed-packet-tight-seam-and-minimum-wheel-cycle.md) with an interval argument rather than a potential certificate.

```js
const E=[[0,3,8,18,29,32,53],[0,6,14,27,41,47,71]],D=[[60,63],[72,75]],ph=[0,3],P=[];
for(let q=2;q<=150;q++)if(P.every(p=>q%p))P.push(q);
const mod=(a,p)=>(a%p+p)%p;
const clash=([a,h],[b,k])=>k-h<D[a][b];
const shape=X=>[...new Set(X.flatMap(([a,h])=>E[a].map(i=>i+h)))].sort((a,b)=>a-b);
const adm=(S,cap)=>P.filter(p=>p>5&&p<=cap).every(q=>new Set(S.map(x=>x%q)).size<q);
function extend(R,cap){
 let T=[];for(const [X,S] of R){
   const hmax=Math.max(...X.map(([a,h])=>h+Math.max(...D[a])));
   for(let a=0;a<2;a++)for(let h=X.at(-1)[1]+1;h<hmax;h++)
    if(!mod(h-ph[a]+ph[X[0][0]],15)&&X.some(z=>clash(z,[a,h]))){
     const Y=[...X,[a,h]],U=shape(Y);if(adm(U,cap))T.push([Y,U]);
    }
 }return T;
}

function sweep(cap){
 const Q=P.filter(p=>p>5&&p<=cap),M=Q.reduce((s,p)=>s*p,15);
 let R=[[[[0,0]],E[0]],[[[1,0]],E[1]]];
 const marks=[],counts=[],terms=[];
 while(R.length){
   counts.push(R.length);
   marks.push(Math.min(...R.map(([,S])=>S.length)));
   terms.push(R.reduce((t,[,S])=>t+Q.reduce((u,p)=>u*(p-new Set(S.map(h=>h%p)).size),1),0));
   R=extend(R,cap);
 }
 const starts=[];
 for(let h=0;h<M;h++)for(let a=0;a<2;a++)if(h%15===ph[a]&&Q.every(p=>E[a].every(j=>(j+h)%p)))starts.push([a,h]);
 const cut=starts.findIndex(([a,h],i)=>h-(i?starts[i-1][1]:starts.at(-1)[1]-M)>=75);
 if(cut<0)throw Error("no linear cut");
 let end=-Infinity,keep=0;
 for(let j=0;j<starts.length;j++){
   let [a,h]=starts[(cut+j)%starts.length];if(cut+j>=starts.length)h+=M;
   if(h-3*a>=end){end=h+(a?72:60);keep++;}
 }
 const val=terms.reduce((a,t,j)=>a+(-1)**j*t,0);
 if(keep!==val)throw Error("two optimizers disagree");
 return [counts,marks.join(),val,terms];
}
const caps=[11,13,17].map(sweep);
if(caps[0][0].length!==12||caps[0][0].at(-1)!==1||caps[0][2]!==13||
 caps[1][0].join()!=="2,12,28,22,9,2"||caps[1][2]!==139||
 caps[2][0].join()!=="2,12,27,19,4"||caps[2][2]!==1748)throw Error(caps);

```
