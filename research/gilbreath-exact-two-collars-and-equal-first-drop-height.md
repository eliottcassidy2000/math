# Two exact signed collars do not determine when the first unsigned drop occurs

Take half-gaps of consecutive odd primes. Write Δ for signed forward difference and D for absolute difference. A depth-J signed collar reads the left and right entries of each Δ^j row, 0≤j≤J. It is equivalent to knowing the first and last J+1 top symbols exactly, since both changes of coordinates are triangular.

## Width-minimal actual-prime collision with equal drop height

The actual consecutive-prime windows start at **132887** and **2865617**; the complete lists and direct primality replay are below. Their half-gap words and unsigned left edges are:
```
3,9,9,9,1,2,4,3 → 3,6,6,6,2,5,3,2
3,9,9,1,9,2,4,3 → 3,6,6,2,6,1,3,2
```
The two signed collars through depth two are exactly (3,6,−6) and (3,−1,−3) in both windows. The first unsigned step has height 6, and both first strict drops land at 2, but at depths **four and three**, respectively. The two inputs also have the same ordered top row mod 8, total prime span 80, and starting class 17 mod 30. The full triangles do not have identical valuations.

Width eight is minimal under those endpoint and span controls: there are six fixed entries, and at width seven their common sum fixes the only other entry. This is not a claim about the least prime witness.

A second actual-prime pair, starting at **596929** and **709909**, holds a different stronger mark fixed:
```
2,4,11,7,3,2 → 2,2,5,2,1,1
2,4,3,15,3,2 → 2,2,1,10,1,1
```
Both exact signed collars through depth one, the full triangle of 2-adic valuations, ordered top mod 8, span and starting class 19 mod 30 agree. The first drops are at depths three and two, to 2 and 1 respectively. This is not a simultaneous equal-drop-height and full-valuation match.

## All collar depths, equal drop value, and exact wheel admissibility

Put L=J+1≥2 and W=2L+2, and index top cells 0,…,W−1. Use baseline a·2^i−1 with a≡3 mod 4. The two unobserved sites are d=L,e=L+1. Set Q=2^s with s>W and a>(e+1)Q·2^W. Add (−(e+1)Q,+(e+1)Q) at (d,e) for tape X, and (Q,−Q) there for tape Y. In every positive depth r, the baseline signed value a·2^i exceeds the possible perturbation (e+1)Q·2^r. So every signed difference stays positive and the signed and unsigned triangles coincide. Their valuations agree cell by cell since each baseline valuation is below s, and their entire tables agree mod Q. Both full collars and the span are fixed. On the left each tape first rises from a−1 to a. Tape X drops to a−(e+1)Q at depth d. Tape Y rises to a+Q at depth d, and drops to the exact same a−(e+1)Q at e, because the coefficient of site e−1 in Δ^e is −e. Thus W is again the smallest viable width under the shared literal ends and sum.

Multiplying every half-gap by the primorial through W+1 makes the W+1 listed prime offsets admissible: modulo every small prime they all lie in one class, and beyond W+1 they cannot cover all classes. Scaling preserves the exact matches and drop depths. These templates are not unconditional prime witnesses at arbitrary depth. Under Dickson, one can force every omitted offset inside each span composite by choosing for it a private prime bigger than the span and a CRT starting class avoiding all listed offsets there. The resulting affine forms are still admissible; all other primes retain the original checks. Dickson then gives a consecutive-prime realization for each template.

## Replay

```js
const W=[[132887,132893,132911,132929,132947,132949,132953,132961,132967],[2865617,2865623,2865641,2865659,2865661,2865679,2865683,2865691,2865697],[596929,596933,596941,596963,596977,596983,596987],[709909,709913,709921,709927,709957,709963,709967]];
const prime=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;};
const v2=n=>n?31-Math.clz32(n&-n):99;
function replay(P){
 const list=Array.from({length:P.at(-1)-P[0]+1},(_,i)=>i+P[0]).filter(prime);
 if(list.join()!==P.join())throw Error('not consecutive');
 const h=P.slice(1).map((x,i)=>(x-P[i])/2), D=[h], S=[h];
 for(let a=h,b=h;a.length>1;){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));b=b.slice(1).map((x,i)=>x-b[i]);D.push(a);S.push(b);}
 const E=D.map(x=>x[0]), t=E.findIndex((x,i)=>i>0&&x<E[i-1]);
 return {h,D,S,E,t};
}
const T=W.map(replay);
for(let i=0;i<4;i+=2){let a=T[i],b=T[i+1],depth=i===0?2:1;
 if(!a.h.every((x,j)=>(x-b.h[j])%8===0))throw Error('mod8');
 if((W[i][0]-W[i+1][0])%30||W[i].at(-1)-W[i][0]!==W[i+1].at(-1)-W[i+1][0])throw Error('wheel');
 if(a.S.slice(0,depth+1).some((r,j)=>r[0]!==b.S[j][0]||r.at(-1)!==b.S[j].at(-1)))throw Error('collar');
}
if(T.map(x=>x.t).join()!=='4,3,3,2'||T[0].E[4]!==T[1].E[3])throw Error('drop');
if(T[2].D.flat().map(v2).join()!==T[3].D.flat().map(v2).join())throw Error('valuations');
```

## Context

The [earlier five-gap witness](https://github.com/eliottcassidy2000/math/blob/437de6075206ad3b6d638b4ea3af39e0b8871444/research/gilbreath-unsigned-first-drop-moves-under-identical-valuation-triangles.md) fixed fewer literal end cells. The [composable cap handoff](https://github.com/eliottcassidy2000/math/blob/437de6075206ad3b6d638b4ea3af39e0b8871444/research/gilbreath_cap_handoff_composable_boundary_summaries_20261215.md) uses collars only through their certified depth; here the hit occurs beyond it. The [Euclid phase chain](https://github.com/eliottcassidy2000/abstract-structures/blob/0e419047335d335df8b4fd62564afe742234dea8/research/gilbreath-packed-15-phase-fault-prime-chain-through-2999999.md) retains integer seam receipts; these collisions do not test its selected 21 joins. The [first-source mixed fault curve](https://github.com/eliottcassidy2000/math/blob/437de6075206ad3b6d638b4ea3af39e0b8871444/research/ramanujan-gilbreath-first-source-boundary-mark-fault-curve.md) controls binary fault counts, not timing of the positive unsigned hit. No witness here is on the leading wall starting at prime 2.
