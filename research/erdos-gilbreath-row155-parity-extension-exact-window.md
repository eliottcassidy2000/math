# Parity extension gives an exact row-155 window at every scale

Let f(d) be the minimum number of fixed physical XOR masks that separate every pair of the 20 actual Gilbreath row-155 words by Hamming distance at least d. As in the [76-read uniform construction](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md), masks can be repeated and an arbitrary XOR of the allowed physical coordinates is one read. This is a read-count result for the finite panel, not a statement about infinite prime renewal.

## Exact odd-to-even transfer

For every odd d, **f(d+1)=f(d)+1**. Append the XOR of all existing masks. On any pair the appended bit is exactly the parity of its old distance, rounding that distance up to the next even integer. This is one physical mask, not a request to score an already received, potentially faulty set of reports. For the reverse inequality, delete any column from a bank at distance d+1. This argument applies to any fixed language and any linear mask palette closed under XOR.

Every cut separates at most 10·10=100 of the 190 pairs. Thus f(q)≥⌈19q/10⌉, and for odd d the transfer improves the lower bound to ⌈19(d+1)/10⌉−1. For q a multiple of 10, equality in the first bound implies every pair has distance q and every cut is balanced. The predecessor's uniform divisibility theorem therefore excludes equality unless 40 divides q. In particular for d congruent to 9, 19 or 29 mod 40, f(d) exceeds the improved odd bound by at least one. There is no asymptotic exception to either parity identity or strictness statement.

## Exact four-distance window

For every integer j≥1:
| Required distance | Minimum physical reads |
|---|---:|
| 40j−3 | 76j−4 |
| 40j−2 | 76j−3 |
| 40j−1 | 76j−1 |
| 40j | 76j |

Use j copies of the uniform design. The d=40j claim is exact by counting cut capacity, and d=40j−1 follows by parity transfer. For d=40j−2, delete the three coordinate masks 11754, 17454, 27076 from one copy. Their XOR is zero, so every pair loses either zero or two separating columns, never three. This uses 76j−3 columns, reaching ⌈19(40j−2)/10⌉. The odd neighbor d=40j−3 follows by parity transfer again. In the one-error-robustness interpretation (distance 2t+1), this settles the exact read counts at t=20j−2 and t=20j−1 for every j, with no transient.

A second disjoint triple, 12446, 21221, 25211, also XORs to zero. Deleting both triples gives f(40j−4)≤76j−6, leaving just one bit of uncertainty: `76j−7 ≤ f(40j−4) ≤ 76j−6`. The parity transfer gives the same one-bit bracket shifted down by one at d=40j−5. A sufficient way to close both brackets at the lower end would be a 76-read, distance-40 uniform bank containing the seven nonzero masks of a 3-dimensional subspace: exactly zero or four of those seven separate any pair. The displayed bank does not contain such a subspace, so finding one requires changing the bank or changing the deletion pattern. The underlying structural link is that the XOR relation constrains *every pair in the same bank*, rather than average cut loads.

## Replay against the published mask list

Let M be the 76 coordinate masks in the predecessor and C its 20 coordinate words. The following consumes those lists directly; the triples must be removed as physical occurrences, not synthesized from existing reported values.

```js
const parity = x => { let b=0; for (;x;x&=x-1) b^=1; return b; };
const X=[11754,17454,27076], Y=[12446,21221,25211];
if ([X,Y].some(T=>T.reduce((a,b)=>a^b,0)!==0)) throw Error("nonzero sum");
function omit(T) {
  const B=M.slice();
  for (const m of T) {const i=B.indexOf(m); if(i<0) throw Error("missing mask"); B.splice(i,1);}
  let d=Infinity;
  for(let i=0;i<C.length;i++) for(let j=0;j<i;j++)
    d=Math.min(d,B.reduce((s,m)=>s+parity(m&(C[i]^C[j])),0));
  return [B.length,d];
}
console.log(omit([]),omit(X),omit([...X,...Y])); // [76,40], [73,38], [70,36]
```
