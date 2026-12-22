# Linear odd-table sweep for the physical minimum, and the two missing +1 rails

This improves [Euler's two-list affordable-action sweep](https://github.com/eliottcassidy2000/math/commit/905c22711c1e932abf11f0ca4a5cfbdac914f0c1), using [the one-extra-halving global window](https://github.com/eliottcassidy2000/math/commit/eeeaef3a64e247d2c3f4faadb886aae4d79050c4). For targets in a hypothetical divergent component, [the high-orbit comparison](https://github.com/eliottcassidy2000/math/commit/37cd1c6568d7efbf548054682c854b670cd5ed15) means even the second slot can be dropped.

**Theorem.** For each remaining odd depth j the ordinary inverse table, or the terminal-unit variant, can compute the exact maximum affine carry at both shortest total exponent g and g+1 in O(3^j) exact integer operations, with O(3^j) memory. Summed over j<=h the same asymptotic operation count holds. There is no separate traversal of the affordable-action lists. The physical minimum of all h-odd inverse words at a fixed nonperiodic target is then just the smaller of two explicit affine evaluations. Backpointers may restore witnesses. This statement concerns unrestricted inverse words, or the terminal-unit constraint, not a first-hit filter.

For the ordinary terminal case, at each depth h>=1 precisely **two** unit residue classes modulo 3^h lack a word at shortest cost plus one: y=−1 and y=−1/2. Their minimum costs are h and h+1, respectively, with the same carry 3^h−2^h. Every other ordinary address realizes both budget levels.

## The marked carry eliminates the output-sensitive action traversal

Let D_j(r) be minimum total exponent at target residue r and store C_(j,b)(r) for b=0,1, the greatest carry at cost D_j(r)+b. An absent budget has no carry. For a fixed actual target y in the residue class, the minimum physical integer at that cost is exactly

    (2^(D_j+b) y − C_(j,b))/3^j.

The actual integer need not be separately tracked per residue **because we retain the affine carry in the same frame**. At equal cost the slope is fixed and larger carry always gives smaller integer. This is not a scalar quotient based on residue alone.

If the first odd inverse offset is a, write z=(2^a y−1)/3. A tail with cost d+b and carry C has full exponent a+d+b and carry

    R=2^(d+b)+3C.

In particular R depends only on the named landing z at the reduced ternary modulus, not on the offset a. No suffix lying more than one above its own minimum could contribute to a globally shortest+1 path: replacing the suffix by a minimum one would save at least two at that same first landing. Thus the two carry slots are sufficient under composition.

For modulus m=3^j (or 3^(j+1) in the unit variant), let P=2m/3 and y_i=2^i mod m. On the doubled table, a source index i can use any later index k with y_k=1 mod3 and a valid tail at z=(y_k−1)/3. Write v=d+b for its retained exponent. That action's candidate has cost key k+v, and attached carry 2^v+3C. Subtracting i converts its key to actual total exponent. Scan backwards and maintain only the smallest key and the maximum carries at that key and key+1. When a new key is smaller by one, move the old shortest carry to the new +1 slot; if smaller by at least two discard both old slots. Ties take the maximum carry. At source i read the accumulator *before* inserting actions at i. This yields exactly the marked table for all sources in a single sweep. Any offset exceeding P is dominated by its period-shorter copy by at least P>=2, so the doubled sweep is safe even at small moduli.

We visit O(P) landings and try at most two tail slots per landing. Carry bit lengths are O(h) by the earlier linear cost bound, so O(3^h) counts integer operations, not unit-cost arbitrary-precision bit operations. For witnesses, store along each retained carry the attaining landing index and its suffix budget; the offset for querying source i is k−i. Ordinary y uses j digits, terminal-unit uses j+1. Evaluating both top carries at any actual unit y gives the real minima across these two costs. At a fixed endpoint in the divergent class one slot suffices.

## Two exceptional ordinary rails, exactly

The exceptional targets at depth h are residues −1 and −1/2 modulo 3^h. The former admits the all-offset-one reverse word, cost h, since every suffix is again −1. Cost h+1 would have precisely one offset 2 after a run of ones, which cannot occur at a residue −1 mod 3. The latter has first offset necessarily even; its minimum first offset 2 lands on −1, giving cost h+1. Cost h+2 would need first offset 3 (illegal), or a later single offset 2 (illegal on the −1 rail). The composed carry in both cases is 3^h−2^h.

Induct on h. At h=1 there are just these two unit addresses. For h>=2 select any shortest first action a, with landing z at depth h−1. If z is not exceptional, the induction hypothesis supplies a suffix one above minimum. If z=−1/2 at that depth, using a+2 instead changes the landing to −1 and its minimum suffix cost decreases by one, giving exactly one extra total step. If z=−1 and a>=3, using a−2 instead lands on −1/2 and its suffix cost increases by one, decreasing total cost by one: contradiction to shortestness. Therefore in this last case a=1 or2, and the source is −1 or −1/2 respectively. No other ordinary residue can lack the second budget.

This explains the numerical counts 0,4,16,52,160,484,... of ordinary +1-active classes, exactly 2·3^(h−1)−2. It is a structural terminal exception, not a claim that the extra budget ever wins the physical comparison. In the terminal-unit variant there are additional missing +1 classes, and the recurrence still handles them.

## Exact replay

The implementation below tests the single sweep against a direct circular offset scan at every state through depth 7 in both modes, using exact BigInt carries. At h=7, ordinary extra-active addresses number 1456 of 1458; unit-terminal extra-active addresses number 3686 of 4374.

```js
function build(H,terminalUnit=false,check=false){
 let old=terminalUnit?Array.from({length:3},(_,r)=>r?[0,[0n,null]]:null):[[0,[0n,null]]],stats=[];
 for(let j=1;j<=H;j++){
  const m=3**(j+(terminalUnit?1:0)),p=2*m/3,N=Array(m).fill(null);let y=1,min=Infinity,C=[null,null];
  function insert(A,R){
   if(A<min){C=A===min-1?[R,C[0]]:[R,null];min=A}
   else if(A<=min+1){let b=A-min;if(C[b]===null||R>C[b])C[b]=R}
  }
  for(let k=2*p-1;k>=0;k--){
   y=(y+(y%2)*m)/2;
   if(k<p)N[y]=[min-k,C.slice()];
   if(y%3!==1)continue;
   let t=old[(y-1)/3];if(!t)continue;
   for(let b=0;b<=1;b++)if(t[1][b]!==null)insert(k+t[0]+b,(1n<<BigInt(t[0]+b))+3n*t[1][b]);
  }
  if(check){
   for(let r=1;r<m;r++)if(r%3){
    let min=Infinity,C=[null,null],u=r;
    for(let a=1;a<=p;a++){u=2*u%m;if(u%3!==1)continue;let t=old[(u-1)/3];if(!t)continue;for(let b=0;b<=1;b++)if(t[1][b]!==null){let A=a+t[0]+b,R=(1n<<BigInt(t[0]+b))+3n*t[1][b];if(A<min){C=A===min-1?[R,C[0]]:[R,null];min=A}else if(A<=min+1){let d=A-min;if(C[d]===null||R>C[d])C[d]=R}}}
    if(N[r][0]!==min||N[r][1][0]!==C[0]||N[r][1][1]!==C[1])throw Error([j,r])
   }
  }
  stats.push({j,units:N.filter(Boolean).length,extra:N.filter(x=>x&&x[1][1]!==null).length,maxCost:Math.max(...N.filter(Boolean).map(x=>x[0]))});old=N;
 }
 return {old,stats}
}
for(let unit of [false,true]) console.log(build(7,unit,true).stats);
```

## Archive transfers

- [998001 whole-window composable carry](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/05-knowledge/results/decimal_998001_composable_carry_operator_and_proof_forge_20261209.md): integer carry makes composition exact without exposing all the raw state; here the max carry at a fixed slope closes the physical min operation.
- [AMM12592 closing-arc extractor](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/05-knowledge/results/hadwiger_pollock_closing_bits_20261129/EXTRACTOR.md): retain precisely the decision-relevant bit at a marked stopping time. Here the two cost slots keep only their best affine carry, not all witness indices.
- [Zsigmondy sixth-clock wheel carry](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/gauss-zsigmondy-six-clock-prime-wheel-carry.md): distinguish the physical paired rail from the scalar count of its addresses. Here the two exceptional unit rails are fixed by the exact doubling/ternary update and account for all missing ordinary second-budget classes.

The cycle and divergent cases remain separate; exact optimization is not universal descent.
