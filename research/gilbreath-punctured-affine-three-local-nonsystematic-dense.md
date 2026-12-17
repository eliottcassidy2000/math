# Dense three-local reads without compulsory flags: exact on punctured affine spaces

For m=3^d−1 with d≥4, put H=(3^(d−1)−1)/2 and K=3H=m/2−1. If repetitions are allowed and charged, the exact number of fixed XOR queries of size at most three, with **no compulsory direct flag reads**, is

    ceil(mD/3)  at every distance D ≥ K.

For 80 flags this gives every distance from 39 onward, including exactly 2,027 reads at distance 76. With compulsory direct reads the same construction proves the exact m+ceil(mk/3) count for every k≥1 at distance k+1. The lower bound in either case is counting the incidences demanded by singleton differences.

This continues the [punctured affine construction](https://github.com/eliottcassidy2000/math/blob/724b25541ab18b69ad5eba539aa6814952187550/research/gilbreath-three-local-punctured-affine-dense-incidence.md) and is complementary to the [small-distance non-systematic cyclic banks](https://github.com/eliottcassidy2000/math/blob/7f00f38c9d4780dc3f8dada65d9f95d0f9d41422/research/ramanujan-gilbreath-cyclic-distance-five-repair-at-18-and-30.md). In both, a small inverse witness proves something degree counts cannot.

## Cost of recovering a punctured plane

Use the line bank consisting of every affine line of F₃^d not containing the origin. The previous construction gives exactly K checks through each named flag. In a linear plane through the origin there are 8 flags and 8 retained lines. Its binary parity map is invertible: summing the three retained lines through u gives x_u plus the sum of the six bits outside the line through 0 and u. If all reports vanish, comparing the sums for u and −u forces each opposite pair equal. The sum of the outside pairs then vanishes and so does x_u.

More quantitatively, each inverse unit syndrome has weight exactly five. Label a point (a,b) by a+3b. The support {1,3,4,6,7} gives a single odd line {1,4,7}, checked below. Every off-origin line can be sent to every other by a linear automorphism: send a point off its direction and a generator of that direction to the corresponding independent pair for the desired line. Thus by linearity a restriction with s_P nonzero flags and w_P odd checks satisfies s_P≤5 w_P.

Every named flag lies in H linear planes, and every retained affine line belongs to exactly one, its span with the origin. Hence for total support s and odd checks w, summing the local inverse inequality gives

    w ≥ Hs/5.

This is a lower bound on dense differences; unlike a witness chosen in just one plane through one support point, it counts all marked point-plane incidences.

## Exact second weight and capacity

The usual pair-overlap bound gives w≥s(K+1−s) when 2≤s<K. This is at least 2K−2 on that interval. When s≥K the total plane bound gives w≥Hs/5≥2K, since H≥13. Consequently singletons give exactly K, whereas the least nonsingleton weight is exactly 2K−2, attained by two flags whose affine line does not contain the origin. With direct reads that same least nonsingleton weight is exactly 2K: the pair gains two direct replies, and dense supports cannot lower it.

To raise the singleton weight from K to K+t, add checks containing each flag exactly t times. For every block of three incidences use one cyclic orbit of consecutive triples; for each of the at most two remaining incidences use a partition into triples and a final pair. Since m≡2 mod 3, these use exactly ceil(mt/3) rows. The old count mK/3 is integral. Extra replies never lower a received weight, so the construction meets the singleton lower bound up to distance 2K−2 without direct reads, or 2K with them. Smaller systematic k was proved by the packet selection in the earlier note. This does not claim distinct checks in the augmented bank.

## Close the gap, then repeat

For the missing distance 2K−1 use one dense bank and the same supplement with t=K−1. The supplement contains a full cyclic consecutive-triple bank. If all those replies vanish, subtract successive equations to get period three; since gcd(m,3)=1 the input is constant, and any one triple then forces zero. Thus every nonsingleton gains at least one reply on top of 2K−2, while singletons have the required 2K−1.

For any D=aK+t with a≥2, 0≤t<K, use a copies of the dense bank and the supplement of degree t. The nonsingleton bound a(2K−2) ≥ aK+K−1 ≥ D is enough. This closes all larger distances with the same incidence equality. With direct reads present just add one full direct block (not a copies), applying the argument to D=k, and use the prior packet construction for k<K. In particular the punctured m=80 family has **no upper distance cutoff** under the repeated-report convention. The disjoint full affine families in [this independent all-distance result](https://github.com/eliottcassidy2000/math/blob/83767065f8e4290a3862a8f2f94df8a05d9e9784/research/heraclitus-gilbreath-three-local-affine-all-distances-and-six-flag-obstruction.md) have a different flag count and do not require this puncture step.

The small-plane inverse replaces the global search over low-weight syndromes with a geometric covering count. The endpoint applies to a finite flag readout, not the arithmetic prime wall.

## Replay
```js
const L=[[1,4,7],[1,5,6],[1,3,8],[2,5,8],[2,3,7],[2,4,6],[3,4,5],[6,7,8]];
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const inverse=Array(256).fill(-1);
for(let a=0;a<256;a++){
 let b=0;
 L.forEach((row,i)=>{b|=row.reduce((s,j)=>s^(a>>(j-1)&1),0)<<i;});
 if(inverse[b]>=0||wt(a)>5*wt(b))throw Error([a,b]);
 inverse[b]=a;
}
if(inverse[1]!==109||L.some((_,i)=>wt(inverse[1<<i])!==5))throw Error("impulses");
for(let d=4;d<=9;d++){
 const m=3**d-1,H=(3**(d-1)-1)/2,K=3*H;
 for(let s=2;s<=m;s++){
  const v=s<K?s*(K+1-s):Math.ceil(s*H/5);
  if(v<2*K-2)throw Error([d,s,v]);
 }
 for(let t=0;t<=K-1;t++){
  const rows=(m*K)/3+Math.floor(t/3)*m+(t%3)*Math.ceil(m/3);
  if(rows!==Math.ceil(m*(K+t)/3))throw Error("ceil");
 }
}
```
