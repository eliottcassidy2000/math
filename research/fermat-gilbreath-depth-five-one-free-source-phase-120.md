# Depth-five Gilbreath support needs phase 120 with just one free source

[Fixed-depth phase support](https://github.com/eliottcassidy2000/math/blob/1b7f00b8f7d571a0926a9bb4a0c2acc550e376cc/research/heraclitus-gilbreath-fixed-depth-phase-support-and-odd-hole.md) proves that each depth has a uniform interval-and-residue description and that its normalized common modulus must contain every coefficient in the Pascal row. Switching signs can force strictly more phase than an entirely monotone cone.

**Theorem.** At depth five, fix five of the six sources and let one range in a finite step-M progression. Screens may bound any intermediate or output cell by finite step-M progressions. There is a universal bound, independent of M and of the widths, on the number of step-120M progressions whose union is the exact output support. Moreover a normalized common modulus works in this sense if and only if it is a multiple of 120. The binomial lcm at this depth is just 10. This is not an assertion that 120 suffices with several independently varying sources.

On each affine sign interval an apex derivative is a sum of signed paths from the free source. For zero-indexed source j there are binom(5,j) paths, each with sign ±1. An identically zero input-dependent cell on a piece can be given either formal sign, since its derivative is zero. Consequently possible absolute derivatives by position are subsets of {1}, {1,3,5}, {0,2,4,6,8,10}, and their mirror sets. The lcm of the positive bounds is 120.

For a constructive upper bound split the real parameter line at each successive row's comparison zeros, retaining closed pieces. At fixed j at most 2,3,3,2,1 gates can depend on the variable in the five rows. Each previous piece splits into at most the number of active gates plus one, hence there are at most 288 pieces. On a piece write x=r+Mz. Every cell has constant residue mod M there and the screens therefore either reject the piece or impose linear bounds on z. This leaves an interval of integers. A nonconstant output D+dMz on that interval splits into at most 120/|d| progressions of step 120M; a constant is a singleton. This gives the crude uniform bound 34,560.

For the lower bound, source indices are zero-based:
| Free site | Baseline sources | Absolute slope near baseline |
|---|---|---|
| 1 | 30,28,15,29,27,19 | 3 |
| 1 | 25,14,1,24,23,26 | 5 |
| 2 | 9,25,16,13,12,30 | 8 |

Every comparison is strict in these examples. Dilate the baseline by arbitrarily large positive integers: the same open sign interval around the free coordinate dilates, so the image of a long step-M interval is one long step-|d|M progression. Unless |d| divides L, a step-LM piece inside that support can have at most one point. A uniformly bounded number of pieces is then impossible. Thus 3,5,8 must all divide L. The proof works with no optional screens, so adding screens cannot remove this universal necessity.

**Actual prime input.** The consecutive primes 1586953, 1586971, 1586989, 1587007, 1587011, 1587067, 1587077 give half-gaps (9,9,9,2,28,5). Keep five gaps exact and keep the four-wide band and parity at the third gap, i.e. {7,9}. Along the entire interval 7≤x≤9 the apex is 73−8x. Thus exact support is {1,17}, and the parity hull adds seven spurious heights. The actual output is 1 **in this interior cone**, not a test of the infinite prime-2 edge. The alternative 17 is a relaxed-box output, not a second consecutive-prime realization. Within the displayed interval the five rows, written as functions of x, are:

    (0,9−x,x−2,26,23)
    (9−x,2x−11,28−x,3)
    (3x−20,39−3x,25−x)
    (59−6x,2x−14)
    (73−8x)

The marked-tiling analogue is to retain signed path multiplicity at the editable port: mod 2 sees only Pascal parity, and even the all-parallel Pascal mark cannot tell you the folded support phase. The next proof test is to keep these signed phases plus shared-input constraints in two overlapping cones. The single-source result does not supply prime adjacency or settle Gilbreath.

```js
function unfold(x,j=-1){
 let row=x.map((v,i)=>[v,+(i===j)]), min=Infinity;
 while(row.length>1)row=row.slice(1).map(([b,d],i)=>{
  const [a,c]=row[i];min=Math.min(min,Math.abs(b-a));
  return [Math.abs(b-a),Math.sign(b-a)*(d-c)];
 });return {value:row[0][0],d:row[0][1],min};
}
for(const [x,j,d] of [[[30,28,15,29,27,19],1,3],[[25,14,1,24,23,26],1,5],[[9,25,16,13,12,30],2,8]]){
 const u=unfold(x,j);if(u.min===0||Math.abs(u.d)!==d)throw Error(JSON.stringify(u));
 for(const k of [1000,10000,100000])for(const e of [-10,0,10]){
   const y=x.map(v=>k*v);y[j]+=e;
   if(unfold(y).value!==k*u.value+e*u.d)throw Error("dilated chamber");
 }
}
function prime(p){if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true}
const P=[];for(let p=1586953;p<=1587077;p++)if(prime(p))P.push(p);
if(P.join()!=="1586953,1586971,1586989,1587007,1587011,1587067,1587077")throw Error(P);
const G=P.slice(1).map((p,i)=>(p-P[i])/2);if(G.join()!=="9,9,9,2,28,5")throw Error(G);
for(let x=7;x<=9;x+=1/8){const A=G.slice();A[2]=x;if(unfold(A).value!==73-8*x)throw Error(x);}
```
