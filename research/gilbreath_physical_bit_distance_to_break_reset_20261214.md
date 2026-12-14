# Distance to breaking a reset: keep an odd half-integer witness

The [sharp price threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/67fb959782897adf333a8637aca5d49fb54ef06a/cards/marked-ray-escape/gilbreath-copy-reset-price-threshold.md) tells when a fixed window ceases to erase its incoming optimization message as the prices change. Keep the prices fixed instead, and edit individual physical signs in the observed columns. There is an exact distance-to-nonreset decoder. The two unit-price, eight-copy critical windows of the million-sign test have different distances: **one physical sign flip** for twist zero, **two** for twist one, even though the price threshold is exactly one in both.

This measures the robustness of an edit optimizer. An edited sign is not an actual alteration of the prime sequence, and reset here is not erasure of an integer Gilbreath height.

## 1. A half-integer path is equivalent to nonreset

Take integer sign price \(a=p>0\) and integer gap price \(b=q>0\), clearing denominators for any rational ratio. Each observed column is a bit mask of width \(m\); use minus signs for set bits after undoing any fixed twist. Between corrected masks \(x,y\) the edge sum is \(J=m-2\,\mathrm{dist}_H(x,y)\), and the next field sum is \(H=m-2|y|\). For an unclipped message \(d\),
\[
 d'=pH+\operatorname{sgn}(J)d,\qquad |d|<q|J|.
\]
As in the [interval criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/682e47efef2debbb9693ec37add393eb6b381d9d/cards/marked-ray-escape/gilbreath-copy-exact-reset-interval.md), all transported intervals have **integer** endpoints at these scaled prices. Nonreset means their intersection has positive width, equivalently it contains a half-integer in its strict interior. Following that witness encounters no clipping along the whole window, and each update carries an odd half-integer to another one. Conversely such a strictly interior path implies a nonzero interval of messages survives, by finitely many strict inequalities. A trajectory sitting at an endpoint cannot certify nonreset.

Therefore use a shortest-path dynamic program with state (last corrected column mask, \(u=2d\) odd), where all nonterminal messages have \(|u|<2qm\). Charge for changing the observed column to its corrected mask, using Hamming distance or arbitrary nonnegative per-bit costs. At the first column allow every odd \(u\) in range and every corrected mask. A transition to \(y\) is legal if \(|u|<2q|J|\), sends \(u\) to \(2pH+\operatorname{sgn}(J)u\), and charges the next column once. The message after the final edge need not remain in the range. This directed acyclic graph gives an exact optimum, edit witness, and a transported half-integer that survives. Bits fixed by a user-supplied anchor simply have forbidden substitutions.

## 2. Compress predecessors by Hamming balls

At fixed incoming \(u\), legal positive edges to mask \(y\) read predecessors inside the Hamming ball of radius
\[
 R(u)=\left\lfloor\frac{2qm-|u|-1}{4q}\right\rfloor
\]
about \(y\). For negative edges use the same radius about \(\bar y\). Indeed on the positive branch the inequality is \(4q\,\mathrm{dist}_H(x,y)<2qm-|u|\); on the negative branch complementing \(y\) reverses the edge sign. The outgoing message only uses the sign, not the exact edge magnitude, so a minimum over that ball is enough. On the Boolean cube the minimum of a table over all radius-\(R\) neighborhoods is found by \(R\) rounds of one-edge min propagation, with a self-loop. This takes \(O(mR2^m)\) operations per table. Instead of using all \(4^m\) pairs, the exact decoder takes \(O(Wqm^3 2^m)\) operations on a \(W\)-edge window, with predecessor pointers if a witness is desired. This is a fixed-copy method, not a polynomial bound in the copy count.

For two copies a closed form follows from the [exact run criterion](https://github.com/eliottcassidy2000/math/commit/79d8e2c4854b82b795bdf071d09c1bbcd3bdd12c). A nonreset window must have one identity/complement relation throughout, since changing relation gives a zero edge. For \(W>\lceil2q/p\rceil\) an agreeing relation cannot survive, so the exact number of physical sign flips to break reset is the number of agreeing observed columns in that window. For \(W\le\lceil2q/p\rceil\), either constant relation survives, and the optimum is the smaller count of the two relations.

## 3. Two different physical margins at the same arithmetic threshold

Use zero-based copy-row indices and the same physical column coordinates as the price-threshold card. The critical twist-zero window is updates 114443 through 114462 inclusive, and the critical twist-one window is updates 103425 through 103444 inclusive.

| Twist | Minimum sign flips | A minimizing set (copy row, column) | Surviving transported interval |
|---:|---:|:---|:---|
| 0 | 1 | (5, 114450) | (0, 2) |
| 1 | 2 | (7, 103436), (0, 103437) | (−2, 0) |

For twist one, the original witnessed equality resets share the middle edge 103437, so a count of disjoint witnesses alone does not prove the two-edit lower bound. The exact decoder checks it. A smaller independent replay needs only zero and all 168 one-cell substitutions and the given two-cell witness:

```js
const B=1<<17,N=8*B,L=17000000,sieve=new Uint8Array(L>>1),c=new Uint8Array(N);
let n=0;
for(let p=3;p*p<L;p+=2)if(!sieve[p>>1])for(let i=p*p;i<L;i+=2*p)sieve[i>>1]=1;
for(let p=3;p<L&&n<N;p+=2)if(!sieve[p>>1])c[n++]=(p>>1)&1;
if(n!==N)throw Error("prime prefix");
function check(start,end,twist,edits){
  const signs=[];
  for(let i=start-1;i<=end;i++){
    let v=[];
    for(let r=0;r<8;r++)v.push(1-2*(c[r*B+i]^((r&1)*twist)^
       Number(edits.some(([a,b])=>a===r&&b===i))));
    signs.push(v);
  }
  let A=0,S=1,lo=-Infinity,hi=Infinity;
  for(let i=1;i<signs.length;i++){
    let J=0,H=0;for(let r=0;r<8;r++){H+=signs[i][r];J+=signs[i-1][r]*signs[i][r];}
    lo=Math.max(lo,-S*A-Math.abs(J));hi=Math.min(hi,-S*A+Math.abs(J));
    const ep=J<0?-1:1;A=H+ep*A;S*=ep;
  }
  return [lo,hi];
}
function survives(p){return p[0]<p[1];}
if(survives(check(114443,114462,0,[]))||check(114443,114462,0,[[5,114450]]).join()!=="0,2")
   throw Error("twist zero");
if(survives(check(103425,103444,1,[])))throw Error("twist one baseline");
for(let i=103424;i<=103444;i++)for(let r=0;r<8;r++)
  if(survives(check(103425,103444,1,[[r,i]])))throw Error("single edit at "+r+","+i);
if(check(103425,103444,1,[[7,103436],[0,103437]]).join()!=="-2,0")
   throw Error("two-edit witness");
```

## Cross-session routes

- [Fermat XOR two-error repair](fermat_phase_preserve_xor_exact_two_error_and_census_20261214.md): preserve the literal aligned bits while pricing wrong replies, instead of adjusting an abstract score alone.
- [Two-pulse Golay excursions](../05-knowledge/results/kaczynski_golay_prescribed_pulse_excursion_joint_optimum_20261212.md): a single intermediate pivot can constrain several candidate routes at once; disjointness cannot be presumed.
- [998001 proof-transfer workshop](../05-knowledge/results/decimal_998001_proof_transfer_workshop_20261209/WORKSHOP.md): keep a witness only in the fibers the first view cannot distinguish. Here an odd half-integer suffices to certify the missed open interval; no continuous optimizer state need be retained.
