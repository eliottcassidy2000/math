# Fixed six-mask readout: the Fano pooling menu

[Erdős's adaptive algorithm](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-brier-six-mask-all-fault-adaptive-pairs.md) uses only the extra pair x XOR y, besides b,x,y. [Fermat's fixed bound](https://github.com/eliottcassidy2000/math/blob/c23a51c8f0e2bba6c7ba618dcb74c90819cb357a/research/fermat-brier240-six-masks-adaptive-mixed-faults.md) uses unrestricted XORs. Giving a fixed reader only a specified subset of pools has the following exact classification.

Write D=2t+e+1 for t silent errors and e located erasures. Each nonzero form is a point of Fano's plane, and the six valid words (b,x,y) with xy=0 have all seven nonzero vector differences. Thus a fixed list succeeds iff each difference v is detected at least D times, counting repetitions. If the menu does not span, identification is impossible. For every spanning menu, the sharp length is:

| Forms allowed | Minimum fixed reads |
|---|---:|
| 3 | 3D |
| 4 containing a Fano line | D+ceil(3D/2) |
| 4 containing no line, or 5 | 2D+(D mod 2) |
| 6 | 2D for D≥2; 3 for D=1 |
| 7 | D+ceil(D/2)+ceil(D/4) |

In particular **all two-site pools, without ever querying a three-site XOR, need 2D** for D≥2. With only the one pair sufficient for optimal adaptive play, the fixed cost is instead D+ceil(3D/2). With one lie these are 6 fixed (all pairs), 8 fixed (one pair), and 6 adaptive (one pair). With two lies they are 10,13,9; unrestricted fixed pools give 10 in that case as well.

## Proof

- Three independent forms each have a private difference, requiring D copies. Four forms containing a line have a private one-dimensional direction outside the line, requiring D reads. The other three forms separate the three nonzero differences in rank two, each read covering two of them. A block with all three forms gives distance two; an independent pair gives distance one. This proves the second row.
- For any omitted form m, use the four difference vectors with m·v=1. Every allowed form hits exactly two of them; hence the fixed length is at least 2D. Four forms with no line are an affine plane q·v=1: three of them form a basis, and the fourth must be their sum. Reading all four gives distance two. Every five-form menu contains such a plane, by taking v orthogonal to both missing forms. This proves attainment by stacking planes, and adding a basis if D is odd.
- To show the odd penalty for five forms, suppose equality 2D holds. Every difference with m·v=1 must then have weight exactly D. Write the multiplicity of q as a(q), with zero for missing forms. Constancy of these four weights makes the nonconstant characters on that affine plane vanish, giving a(q)=a(q+m) for each pair outside {0,m}: their signs are opposite on the affine plane. The second missing form forces both members of one pair to have zero multiplicity. The two remaining pairs, with common multiplicities A,B, give weights 2A and 2B on the two differences in m-perp that distinguish their quotient directions individually. Hence A,B≥ceil(D/2), requiring at least 4·ceil(D/2) reads under equality. For odd D this contradicts 2D. Any four-form cap is a subset of a five-form menu, so inherits the lower bound.
- Six forms contain an affine plane of distance two; the full six-form block has distance three (each difference meets four of the seven forms and loses at most one). Every D≥2 is a nonnegative combination of 2 and 3. For D=1 rank requires three. Finally, the seven-form formula is Fermat's Griesmer/simplex result, with distance remainders 1,2,3 supplied by a basis, the affine plane and the six-form block.

## Tournament and marked-seam dictionary

The [Paley(7) tournament from the hexagonal elliptic chart](https://github.com/eliottcassidy2000/math/blob/31716f21c34cec6ef8462266261c9ee6f7f1221d/research/hardy-mondrian-torus-petersen-riesel-marked-covers.md) supplies these same seven lines: out-neighborhoods are translates of {1,2,4} mod 7. Take `a³=a+1` in F8; the exponents {0,1,3} label the nonzero vectors on the line {1,a,1+a}; multiplication by a cycles its seven translates. This gives an actual design map, not a count analogy. It is the marked out-neighborhood collection that transfers; the raw tournament isomorphism class does not select which queries are physically available. In particular a four-form menu containing an out-neighborhood is measurably worse than the complement of an out-neighborhood.

If physical sites cannot be reused anywhere in the query list, including inside pools, distance is still at most two: each ternary coordinate has only two physical representatives and the six masks include a pair differing only in that coordinate. Thus the fixed two-site improvement for silent errors assumes reuse, and does not enlarge the distinct-site fault regime. This is a result about identifying an already selected finite mask, not constructing better guard covers.

## Replay

```js
const dot=(x,y)=>{let z=x&y;return (z^(z>>1)^(z>>2))&1};
let checks=0;
for(let mask=1;mask<128;mask++){
 const M=Array.from({length:7},(_,i)=>i+1).filter(q=>mask>>(q-1)&1);
 if(Array.from({length:7},(_,i)=>i+1).some(v=>M.every(q=>!dot(q,v))))continue;
 const m=M.length,line=M.some(a=>M.some(b=>a!==b&&M.includes(a^b)));
 for(let D=1;D<=6;D++){
  const n=m===7?D+Math.ceil(D/2)+Math.ceil(D/4):m===6?(D===1?3:2*D):m===5||m===4&&!line?2*D+D%2:m===4?D+Math.ceil(3*D/2):3*D;
  const W=Array(8).fill(0);
  function go(i,r){
    if(i===m)return r===0&&W.slice(1).every(w=>w>=D);
    const q=M[i];
    for(let k=0;k<=r;k++){
     if(go(i+1,r-k))return true;
     for(let v=1;v<=7;v++)W[v]+=dot(v,q);
    }
    for(let v=1;v<=7;v++)W[v]-=(r+1)*dot(v,q);
    return false;
  }
  if(go(0,n-1)||!go(0,n))throw Error([mask,D,n]);
  checks++;
 }
}
if(checks!==552)throw Error(checks);
```
