# Orange needs both arithmetic colour and a marked port

The [strict tile obstruction](https://github.com/eliottcassidy2000/math/blob/2d7234f15e815b0654e0cd92c7b6036cbac04573/research/gilbreath-disjoint-input-staircase-obstruction-and-wall-cuts.md) shows that replacing a height label by more arithmetic digits does not repair the geometry. There are two separate tasks: assign actual input ancestry and retain a usable arithmetic height witness.

## Four layers are necessary on 33 genuine half-gaps

Relax the tiling to allow overlaps **between** different layers but never within one layer. Keep the strict line i=3t−1/2, so a permissible tile [l,r] has l≥3(r−l). The half-cell shift keeps the line disjoint from these tiles while allowing equality at integer cells.

In the first 33 half-gaps starting from 3→5, four inclusion-maximal orange bases share a common interior:
~~~
[21,28] height 2
[22,29] height 3
[23,30] height 4
[24,32] height 2
~~~
Each is safe on its own, but the hull of **any pair** crosses the guard. Therefore they must be in four separate layers, even if a layer permits extra merging elsewhere. Four layers suffice on this prefix: all 15 maximal orange bases fit the guard, and their maximum closed-interval concurrency is four. The usual greedy interval coloring attains it by assigning each interval in left-endpoint order to the first layer whose previous right endpoint is strictly smaller.

The first and last tiles have the same exact apex height, 2. Thus **no layer assignment depending only on apex height, or on any collection of its residues, suffices**. Retain an input address or port as well. The four left indices are distinct mod 4 here, a working local address, not an infinite coloring rule. This is the same distinction as the [square-sum port edits](https://github.com/eliottcassidy2000/math/blob/a919959b04ad258fad211efff33f73d7a55d882a/research/square-sum-marked-21-7-and-24-8-port-edits.md) and the [knight-tour ghost test](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT.md): labels and legal endpoints are separate data. No Hamilton-path identification is needed.

## Colour, signed comparison, and band

For any integer q≥2, a nonnegative height h has codes h=qU+r, with 0≤r<q. At a comparison mark the actual larger parent P and its sibling Q, and set b=[r_P<r_Q]. The child's colour and band are exactly
~~~
r_C = (r_P−r_Q) mod q,
U_C = U_P−U_Q−b.
~~~
Along a true high-parent path this telescopes to U_apex = U_leaf − sum(U_sibling+b). The residue gives the borrow; the quotient says how many levels the route still owes. If every candidate path pays its full starting band, the apex is below q and its residue then tells exactly whether it is orange. This is a conditional certificate, not a claim of repayment for primes. A colour-only bank cannot distinguish h from h+q.

## Literal odd-wedge and Collatz comparison

At odd q the [one-eighth multiplication wedge](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/collatz_stabilized_address_wedge_and_sliding_width_20261209.md) uses positive ordered representatives and sign/exchange marks. The invertible half-sum/half-difference map sends (x,y) to ((x+y)/2,(x−y)/2)=(s,d). It gives xy=s²−d², so flipping one input sign interchanges the two channels up to signs. A multiplication entry without its address is insufficient: (1,6) and (2,3) both give product 6, but have differences 5 and 1, not equal even up to sign mod 21. The individual residue coordinates and their marked lift matter.

Mod 21 separates as mod 3 and mod 7. Above the prime 3, nonzero half-gap residues mod 3 alternate between 1 and 2 when zeros are ignored, because each nonzero step switches the prime's unit class. Mod 7 is an extra channel. In the accelerated odd Collatz step (3x+1)/2^v, the factor 2 is a unit mod 21 and has order 6 (orders 2 and 3 in the factors). Conditional on the correct branch, the residue update requires x mod 21 and v mod 6. Mod 24 separates as mod 3 and mod 8, but 2 is not a unit: numerators 2 and 26 coincide mod 24 while their halves differ. Division by 2^v to obtain the output mod 24 requires the numerator mod 24·2^v and a certified v. The joint 21- and 24-colours give mod 168 when they agree mod 3, but even that static register does not supply the full dyadic lift or height band. The two 3:1 ratios are arithmetically different, independently of their square-sum port behavior.

## Replay of the layer count

```js
const P=[];
for(let p=3;P.length<34;p+=2)if(P.every(q=>q*q>p||p%q))P.push(p);
let a=P.slice(1).map((v,i)=>(v-P[i])/2), F=[];
for(let t=0;a.some(x=>x>=2);t++){
 for(let i=0;i<a.length;i++)if(a[i]>=2)F.push([i,i+t,a[i]]);
 a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
}
F.sort((x,y)=>x[0]-y[0]||y[1]-x[1]);
const M=[];let end=-1;
for(const x of F)if(x[1]>end){M.push(x);end=x[1];}
const G=M.filter(([l,r])=>l<=24&&r>=24);
const omega=Math.max(...P.slice(1).map((_,j)=>M.filter(([l,r])=>l<=j&&j<=r).length));
if(G.map(x=>x.join()).join(";")!=="21,28,2;22,29,3;23,30,4;24,32,2"
  ||M.length!==15||M.some(([l,r])=>l<3*(r-l))||omega!==4)throw Error("layers");
for(let i=0;i<G.length;i++)for(let j=i+1;j<G.length;j++)
 if(G[i][0]>=3*(G[j][1]-G[i][0]))throw Error("merge");
```

The infinite question is now whether provenance-sensitive tiles can be used as certificates while the borrowed quotient debts stay controlled on actual consecutive primes. Extra color data does not make the already-obstructed globally disjoint causal cover feasible.