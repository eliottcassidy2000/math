# Even padding cannot stop the right-lineage Gilbreath flag from growing

Start at the exact terminal row \(0,0,1,0,0\). Work backwards under absolute difference in nonnegative integers; apart from the terminal comparison itself forbid every earlier odd downward difference. A predecessor edge across an output value \(z\) must therefore rise by \(z\) if \(z\) is odd, and may rise or fall by \(z\) if \(z\) is even. Condition on the [right-localized parity lineage](https://github.com/eliottcassidy2000/abstract-structures/blob/921987409f6517cff17350ca64dcbee64da341ea/abstract-concepts/gilbreath-centered-unit-flag-parity-run-obstruction.md), in which the padding is even and the last three parities cycle \(100,111,101,110\). Unlike the [integer-zero-padding theorem](https://github.com/eliottcassidy2000/math/blob/af695f42e4dd7ff9411514151f6f2fcdfd73c95f/research/weil-gilbreath-zero-padded-flag-forced-triangular-growth.md), **the even padding can have arbitrary nonnegative magnitudes, and need not be zero**.

**Theorem.** At reverse depth \(d\), the height is at least \(d\). Thus no uniformly bounded integer lift follows this entire parity lineage, even with unlimited positive even padding. The estimate does not treat the reflected lineage or trajectories which leave the three-bit suffix class.

## Two-column proof

Let \(u_d,v_d\) be the first two values of the final triple, and \(c_d\) the even value just to its left. In a backwards step the three old suffix values become differences between the last four new entries. Since \(u_d\) is always odd, the first two entries of the new suffix satisfy
\[
u_{d+1}=c_{d+1}+u_d,\qquad
v_{d+1}=u_{d+1}\pm v_d.
\]
The sign can be negative only if \(v_d\) is even and \(v_d\le u_{d+1}\). In particular all \(u_d\) are positive odd and nondecreasing; \(v_d\) is even when \(d\) is even and odd otherwise.

At any even depth \(d\), the next step after the choice is forced to add, because \(v_{d+1}\) is odd. Hence
\[
v_{d+2}=u_{d+2}+u_{d+1}\pm v_d>u_{d+2}.
\]
The strict inequality holds in the subtracting branch because the subtracted \(v_d\) is even and cannot equal the odd \(u_{d+1}\). Thus for even \(d\ge2\) one always has \(v_d>u_d\). Starting at \(v_0=0\), \(v_2\ge2\). In a two-step adding branch \(v_{d+2}\ge v_d+2\). In a subtracting branch, \(u_{d+1}\ge v_d+1\) by parity, and monotonicity gives \(u_{d+2}\ge v_d+1\); hence \(v_{d+2}\ge v_d+2\) here too. Induction yields \(v_{2k}\ge2k\). At the intervening odd depth a plus choice yields \(v_{2k+1}\ge2k+1\), and a minus choice requires \(u_{2k+1}\ge v_{2k}+1\ge2k+1\). This proves the height bound.

In particular all flag-free lifts of this right-localized parity crop with cap \(B\) stop by depth \(B\), not just lifts with an exact-zero strip. The preceding parity classification leaves only a reflected candidate if odd runs are capped by three. Reflection changes which sign is forced over an odd drop, so the proof does not automatically apply there. No claim is made about prime windows, the prime-2 wall, or the full Gilbreath conjecture.

## Reflected lineage: finite obstruction with arbitrary even padding

Heraclitus's [parallel right-lineage proof](https://github.com/eliottcassidy2000/math/blob/0269853646932690d25562dc16dafffcac74a0b6/research/heraclitus_gilbreath_right_flag_unbounded_even_padding_20261216.md) obtains the same bound independently; see [Ramanujan's sharp right-hand construction](https://github.com/eliottcassidy2000/math/blob/66a1453cdb3ea21269eba9af847fa4062c70325f/research/ramanujan_gilbreath_right_flag_even_padding_linear_height.md) for equality. The reflected lineage needs a different sign rule. Reverse its coordinates so its odd suffix is again on the right. On this reflected crop an **odd increment must be negative**, and any even increment can have either sign. Keep only the last K values, allow an arbitrary even first entry of the next reversed preimage, and then integrate every retained increment with exactly this rule, never leaving [0,B]. Finally keep the last K of the new row. This is a relaxation: every actual lift projects to an allowed state, including the even new interface value, and discarded compatibility is never used to reject a state.

The resulting finite certificate is stronger than treating the three odd suffix cells alone, which has an infinite cycle in its relaxed state graph already at cap 6. With the padding included, the following caps are excluded by the indicated reverse depth (an empty relaxed state set):

- cap 4: depth 6 using K=8; K=5 gives 6.
- cap 6: depth 10 using K=8; K=5 gives 10.
- cap 8: depth 14 using K=8; K=5 gives 14.
- cap 10: depth 18 using K=8; K=5 gives 22.
- cap 12: depth 26 using K=8; K=5 gives 26.
- cap 13: depth 26 using K=8; K=5 gives 26.

These are upper limits on a possible lifetime, not assertions of earliest extinction for full integer lifts. No claim is made for arbitrary cap B on the reflected side.

```js
function extinction(B,K){
 let S=new Set(["0,0,1,0,0".split(",").slice(-K).join(",")]);
 for(let d=0;d<=30;d++){
  if(!S.size)return d;
  const next=new Set();
  for(const st of S){
   const a=st.split(",").map(Number);
   function g(z,i){
    if(i===a.length){next.add(z.slice(-K).join(","));return}
    const y=z.at(-1),x=a[i];
    if(x%2===0&&y+x<=B)g(z.concat(y+x),i+1);
    if(x>0&&y>=x)g(z.concat(y-x),i+1);
   }
   for(let c=0;c<=B;c+=2)g([c],0);
  }
  S=next;
 }
 return null;
}
const v=[4,6,8,10,12,13].map(B=>[B,extinction(B,5),extinction(B,8)]);
if(v.slice(0,5).map(x=>x.join(",")).join(";")!=="4,6,6;6,10,10;8,14,14;10,22,18;12,26,26")throw Error("crop");
console.log(v);
```
