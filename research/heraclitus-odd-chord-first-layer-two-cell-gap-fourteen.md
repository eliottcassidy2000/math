# Two added cells at an odd chord radius: the sharp gap is fourteen

The [one-cell gap](https://github.com/eliottcassidy2000/math/blob/924ae3101f5ab401662726bb65489652df206b0d/research/chord-arc-chan-pak-first-cell-exponential-gap.md) concerns nested changes. Hardy's [first-layer interaction formula and even-radius exchange](https://github.com/eliottcassidy2000/math/blob/a279451a2dd2be9234092145dea76aa5820b330f/research/hardy-chord-first-layer-exchanges-hamilton-gap-two.md) gives gap two at every even radius R≥6. The same calculation has a different answer on the odd rail: for **every odd integer R≥5**, two-cell boards in the first layer have smallest nonzero count gap **14**, even allowing comparisons between any two positions, not just exchanges with the same singleton charges. Moreover their one-apex Hamilton counts determine the two cells up to simultaneous transpose.

## Why other singleton charges cannot cancel the gap

Set R=2r+1 and measure row offsets from the center row r+1. The eligible positions have integer offsets from −(r−1) through r−1. For a two-cell board let a≥b≥0 be the sorted absolute offsets, and let d≥1 be their distance in rows. Using Hardy's interaction formula, three times the count gain plus four is
```
J = s(a)+s(b)+3 I(d),      s(u)=4^(r+u)+4^(r−u),
I(1)=2,                   I(d)=4^(d−1) for d≥2.
```
The offset bound gives d≤a+b and therefore
```
0 ≤ 3I(d) ≤ 6·4^(a+b−1) ≤ (3/8)·4^(r+b).
```
The loose factor 6 includes the exceptional adjacent pair.

Suppose two boards have different sorted absolute offsets, ordered lexicographically with the larger board parameters (a,b).
* If the largest offset changes, the smaller board has J≤2s(a−1)+(3/8)4^(r+a−1). The larger has J≥s(a)+s(0). Their difference is at least (13/32)4^(r+a)+2·4^r−7·4^(r−a), which exceeds 42 for r≥3 because a≥1.
* If a is unchanged but b decreases, the singleton difference is at least s(b)−s(b−1)≥(9/16)4^(r+b). Subtracting the smaller board's maximal interaction costs at most (3/32)4^(r+b). The difference still exceeds 42 for r≥3, b≥1.

So different offset multisets cannot even tie, much less give a Hamilton-count difference ≤14 in the range r≥3.

## The remaining orientation bit

For fixed a,b, the only nontrivial alternatives up to global transpose occur when a>b>0. Their row spacings are a−b and a+b, differing by at least two. The smallest possible nonzero interaction difference is I(3)−I(1)=16−2=14, attained by offsets of absolute values 2 and 1. All those cells are inside the disk for R≥7. Equal offsets, or a zero offset, allow only one placement up to transpose. Therefore there are no other equal Hamilton-count pairs. At R=5 direct evaluation gives 151 and 165; transpose identifies the two placements giving 151. At R=7 the closest pair gives 2259 and 2273.

There are 2r−1 eligible first-layer cells. Transposition fixes exactly r−1 unordered pairs of distinct cells, namely the off-center mirror pairs. Thus the number of distinct Hamilton-path counts in this family is exactly r(r−1), by the two-element orbit count.

The resulting parity distinction is for **two cells in the first layer of this particular compiler**. It does not rule out a two-path difference on odd radius if other layers or other tournament constructions are allowed, and it does not settle [Chan–Pak Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

## Exact replay

```js
const pow=j=>4n**BigInt(j);
for(let R=5;R<=99;R+=2){
 const r=(R-1)/2, results=new Map(),vals=[];
 const H0=(pow(R)+6n*BigInt(R)-1n)/9n;
 for(let i=2;i<R;i++)for(let j=i+1;j<R;j++){
  let d=j-i, h=H0+(pow(i-1)+pow(R-i)+pow(j-1)+pow(R-j)-4n)/3n
                 +(d===1?2n:pow(d-1));
  let id=h.toString(),other=results.get(id);
  if(other && ((R+1-j)+","+(R+1-i))!==other.join(","))throw Error("not transpose");
  results.set(id,[i,j]);vals.push(h);
 }
 vals.sort((a,b)=>a<b?-1:a>b?1:0);
 let gap=null;
 for(let i=1;i<vals.length;i++){
  let d=vals[i]-vals[i-1];
  if(d && (gap===null||d<gap))gap=d;
 }
 if(gap!==14n||results.size!==r*(r-1))throw Error("gap or number of classes "+R);
}
```
