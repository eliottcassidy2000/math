# What a perpendicular staircase can know without comparison signs

Use interval endpoints (l,r) as the two staircase coordinates. The sign-free question is not whether the data are causal but which arithmetic information can pass through that causal region. Here is an exact obstruction and an exact repair at the next binary bit. It does not settle Gilbreath or give a uniform prime staircase cover.

## Sharp 2-adic precision of a sign-free cone

Given integer top heights a_0,…,a_d with d≥1, relax each operation to an arbitrary sign times (left minus right), keeping the same signed value whenever a cell is reused. For a nonconstant top word put v=min_i v_2(a_i−a_0). The largest modulus that is a power of two and on which **all** relaxed apices agree is exactly **2^(v+1)**.

Subtract a_0 from every top value and divide by 2^v; first differences commute with this reduction and all subsequent differences scale. In the reduced word the parities are nonconstant. Every sign choice gives the same apex mod 2, by Pascal. Conversely, take all signs positive. The first d edge differences at the leftmost coordinate cannot all be even: the depth-k left value has the top entry at index k with coefficient ±1, so zero even-edge parity through cut d forces constant top parity, by Newton triangularity. Choose a left-edge value with odd parity and reverse its sign, leaving all other signs positive. Its change reaches the apex by the **unique** path that stays on the left edge, so the final change is twice an odd number. Undoing the scaling proves sharpness. If the original word is constant, the apex is zero under every sign choice.

## Exactly which marks repair the missing bit

Write a reduced signed value mod 4 as b+2q with b its parity, and write σ_(t,j)=1 for a negated difference at cell (t,j). Over F_2 the second bit satisfies
```
q_(t,j) = q_(t-1,j) + q_(t-1,j+1)
          + (1-b_(t-1,j))*b_(t-1,j+1) + b_(t,j)*σ_(t,j).
```
The middle product is the borrow from subtracting the two low bits. Negation flips the second bit exactly at odd cells. Therefore the next apex bit is an explicitly known constant plus the XOR of precisely those sign marks with **odd cell parity and j a submask of d−t**. In endpoint coordinates that support condition is `j & (d-t-j)=0`, i.e. the two step counts incur no binary carry. This gives the exact fixed bank for independent signs in the relaxed model: leave any such mark unread and flipping it changes the bit; all other marks are irrelevant to this output. In true absolute differences the signs are coupled by integer comparisons. This lemma identifies the signs to certify; it does not assert they can be read or varied freely on actual prime data.

This is a discrete two-axis staircase diagram: the gross past is the triangular interval family, while the live bit layer is cut out by a binary no-carry condition. The marking is analogous to keeping an itinerary sidecar in [Collatz transfer](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_rational_approximants_riemann_sphere_20261013.md); it is not a Collatz conjugacy. Pairwise orientations encode the comparison signs, as in a labelled tournament sidecar, but a freely chosen orientation mask is not a feasible integer triangle. Cross-row shared values have to be respected. The [four-zero grid](https://github.com/eliottcassidy2000/abstract-structures/blob/112e648ff251edacb5aeaf3bdafa3aa157d16287/abstract-concepts/four-zero-grid-pythagorean-curvature-and-prime-wheel.md) instead curries the endpoints of a linear integral; it must not be used as the nonlinear bit rule.

## A failure already on the actual prime wall

For the [parity-toll upper staircase](https://github.com/eliottcassidy2000/math/commit/8dd8593a7355d954590f5319f6eb00bdfdf19125), start with half-gaps between consecutive odd primes, beginning at 3. Its **first false orange on the left edge** is at cut **8**: the exact height is 0 and the upper bound is 2. At cut **14** the exact height is 1 while the bound is 3. The unique odd zero-toll path there ends at the half-gap 3 from 31 to 37. Thus the two-axis geometry is useful, but parity tolls alone do not keep the orange upper envelope off the wall, even for the opening prime prefix.

A separate clean check: the consecutive-prime blocks (977,983,991,997,1009) and (1973,1979,1987,1993,1997) have half-gap rows (3,4,3,6) and (3,4,3,2), equal mod 4. Their true depth-three apices are 2 and 0. Thus even adding unchanged top mod-4 residues with no comparison marks cannot always tell whether a cap-twelve cone is orange. These are interior tests, not a counterexample to the special left edge.

## Replay

```js
const D=a=>a.slice(1).map((v,j)=>Math.abs(v-a[j]));
function apex(a){while(a.length>1)a=D(a);return a[0];}
const primes=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59];
let a=primes.slice(1).map((q,i)=>(q-primes[i])/2), U=[...a], pin=a.map((_,i)=>i);
const out=[];
for(let d=0;a.length;d++){
 out.push([a[0],U[0],pin[0]]);
 let V=[],Q=[];
 for(let i=0;i+1<U.length;i++){
  let l=U[i]-(a[i+1]&1),r=U[i+1]-(a[i]&1);
  V.push(Math.max(l,r)); Q.push(l>=r?pin[i]:pin[i+1]);
 }
 a=D(a); U=V; pin=Q;
}
if(out.findIndex(r=>r[1]>1)!==8 || out[8][0]!==0 || out[8][1]!==2
   ||out[14].join()!=="1,3,9")throw Error(JSON.stringify(out));
if(apex([3,4,3,6])!==2||apex([3,4,3,2])!==0)throw Error("mod-four pair");
```

The next useful prime test is to certify or jointly constrain the marked odd comparisons along the active no-carry support, rather than adding more input residue digits to an independent-sign bound.