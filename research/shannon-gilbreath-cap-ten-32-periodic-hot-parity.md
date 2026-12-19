# Cap ten: long hot windows have 32-periodic parity

Let a be a word of n≥3 half-gaps between consecutive primes above 19, all ordinary gaps at most 10. Let D be adjacent absolute difference and ∆ its binary version (XOR). Put b=Da, c=Db, and m=|c|−1=n−3. The following uses [Littlewood's cap-three carry rule](https://github.com/eliottcassidy2000/math/blob/5cff71836d26a66dc656e65fb93bf61388ea1f9a/research/littlewood-gilbreath-cap-three-pascal-carry-and-prime-gate.md) and the [31-gap pentagon census](https://github.com/eliottcassidy2000/math/blob/0208ad50dc1a2bf8d4bfaae670a0a10132903cc5/research/hadamard-gilbreath-cap-ten-complete-wheel-pentagon-census.md).

**Theorem.** If n≥32 and the apex exceeds 1, it is 2, and the half-gap parity word is 32-periodic wherever both entries exist. More precisely it lies in the kernel of ∆³¹. In particular any disagreement between the parities of a_i and a_(i+32) certifies a binary apex, without evaluating the integer triangle.

1. b uses only 0,1,2,4: its missing value 3 would come from neighboring half-gaps congruent and nonzero mod 3. A 4 next to a 0 in b would require repeating 1 or 5 in a, also forbidden. Hence c is capped at 3.
2. If the parity apex is odd, it is 3 exactly when every b is in {1,4}. Indeed maximal-height saturation forces c to use only 0 or 3; to give an odd apex it must include 3, and the only b residue class mod 3 supporting a jump of 3 is {1,4}. Conversely b confined to {1,4} propagates its marks as three times XOR. The parent gaps of such a cone walk on the literal pentagon 1–2–3–4–5–1. The full wheel rules out such a cone of more than 31 gaps.
3. For even apex, let s be the first all-zero row of the binary c triangle. If s=0, the complete height-2 answer is twice the ordinary Pascal XOR of [c_i=2]. If s≥1, the preceding parity row is all ones. At that depth, the height-three mark at j is 1 exactly when the s entries of c in its cone are in {0,3}, by maximal-height saturation. That cone contains at least one 3 because its parity is odd. The equivalent test on b is that its s+1 entries all lie in {1,4}. The next difference cancels the common 1 and the rest are binary scaled by 2. Thus height 2 occurs exactly when an odd number of these local marks at the submasks of m−s+1 pass.
4. If height 2 occurs with s≥1, at least one height-three mark passed. Its cone uses exactly s+2 original gaps, so s+2≤31. For s=0 this inequality also holds. Since parity commutes with D, ∆^(s+2) kills the half-gap parity word. Thus ∆³¹ kills it; ∆³²=1+shift³² gives the claimed period. Periodicity is a necessary screen, not sufficient for height 2.

This keeps the named local Ferrers/staircase cone only at Pascal-marked addresses, instead of replacing every 0/3 carry by a run of 3s. In the marked-tournament vocabulary this is the distinction between an XOR report and which edges contributed; in the repeated-gap wheel vocabulary it is a bounded arithmetic corridor, not a distribution claim for its genuine prime exits. None of the arguments extends this uniform cap to all prime gaps or proves the wall from 2.

The decoder below matched brute force at all widths 3–12 on 1,594,296 mod-three address-and-word checks (addresses 1 and 2 counted separately). A full prime scan through ten million found height-two windows at each s=0,…,6: e.g. 4,201–4,289 at s=0, 1,225,061–1,225,127 at s=4, and 39,181–39,241 at s=6. The exact proof does not use the finite prime scan.

```js
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const bit=(j,m)=>(j&m)===j;
function decode(a){
  const b=D(a), c=D(b), m=c.length-1;
  let p=c.map(x=>x%2), s=0;
  while(p.some(Boolean)&&p.length>1){p=D(p);s++;}
  const xor=(r,flag)=>{let v=0;for(let j=0;j<=r;j++)if(bit(j,r)&&flag(j))v^=1;return v;};
  const chart=(j,w)=>b.slice(j,j+w).every(x=>x===1||x===4);
  if(p[0])return chart(0,b.length)?3:1;
  if(s===0)return 2*xor(m,j=>c[j]===2);
  return 2*xor(m-s+1,j=>chart(j,s+1));
}
let checks=0;
function replay(r,a) {
  if(a.length>=3) {
    let t=a;
    while(t.length>1)t=D(t);
    if(t[0]!==decode(a))throw Error(a);
    checks++;
  }
  if(a.length===12)return;
  for(let h=1;h<=5;h++)if((r+h)%3)replay((r+h)%3,[...a,h]);
}
for(let r=1;r<=2;r++)replay(r,[]);
if(checks!==1594296)throw Error(checks);
```
