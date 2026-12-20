# Forty dual-lift gap words take nine nonlinear transmitted bits

In each known 40-word group of the [66-gap dual-lift catalog](https://github.com/eliottcassidy2000/math/blob/967f692c0aabfaab5e1620825c74d2c4869bf0ba/research/weil-gilbreath-cap-seven-14-mark-synchronized-gap-decoder.md), the six switch coordinates factor as five allowed states of the constrained triple times three freely chosen bits. The group is trusted, and the sender has already acquired the full word. This prices corruption of transmitted Boolean reports, not errors in physical gap reads or occurrence on actual primes.

| Requirement on transmission | Arbitrary fixed Boolean reports | Fixed affine Boolean functions of the six original switch bits |
|---|---:|---:|
| Injective | 6 | 6 |
| One erasure | 7 | 7 |
| One wrong bit | 9 | 10 |
| One wrong bit and one erasure | 10 | 11 |

For one wrong bit, length 8 fails the radius-one sphere bound: 40·9 > 2^8. Length 9 is the single-coordinate puncture of the binary Best code. The natural indexing uses the five constrained states as the cyclic shift and the three free bits as the signs b,c,d in [Conway and Sloane's pentacode, §2](https://neilsloane.com/doc/Me185.pdf#page=2). Apply the Gray map to the cyclic shift of (c−d,b,c,d,b+c) mod 4. This yields 40 distinct binary length-10 words at distance 4, and puncturing gives distance 3. The little independent replay below checks both distances directly, so no optimal-code classification is needed. For one wrong bit and one erasure, length 9 fails because puncturing would give a length-8 code with distance 3. The no-error and one-erasure rows follow from counting after zero or one puncture; the original six switch bits, with parity appended when needed, attain them.

An affine encoder cannot exploit the 24 forbidden switch assignments. Indeed a 40-element subset S of F_2^6 intersects every translate S+u, since both have size >32. Thus differences of valid words cover every nonzero vector. The affine map must protect its entire 64-element domain with the same distance. At length 9, 64·10 > 2^9 rules out distance 3. For a length-10 construction use a parity-check matrix with the four unit columns first and six more distinct nonzero columns; its code has dimension six and distance at least three. Appending the overall parity bit gives distance at least four; length 10 for that distance would puncture to the impossible length 9 distance-three case. The affine restriction is tied to the original six coordinates; it is not a claim about other information alphabets or a ban on nonlinear relabeling.

This contrasts with the [eight-word Fano transmission optimum](https://github.com/eliottcassidy2000/math/blob/53571a2be04a3caf666645e29535518522e5c6d4/research/euler-gilbreath-eight-word-nonlinear-transmission-optimum.md), where arbitrary Boolean reports do not gain over linear ones. The [physical original-gap read budget](https://github.com/eliottcassidy2000/math/blob/64b830a7de6d3f2743d11c81a8701842e667389a/research/weil-gilbreath-66-dual-lift-ternary-noisy-gap-panel.md) is a third, distinct price.

```js
const gray=[[0,0],[0,1],[1,1],[1,0]], W=[];
for(const b of [-1,1])for(const c of [-1,1])for(const d of [-1,1]){
 const x=[c-d,b,c,d,b+c];
 for(let k=0;k<5;k++)W.push(x.map((_,i)=>x[(i+k)%5]).flatMap(q=>gray[(q+4)%4]));
}
const check=(words,n,d)=>{
 if(new Set(words.map(w=>w.join(""))).size!==n)throw Error("cardinality");
 let min=Infinity;
 for(let i=0;i<n;i++)for(let j=0;j<i;j++)
  min=Math.min(min,words[i].filter((x,k)=>x!==words[j][k]).length);
 if(min!==d)throw Error("distance");
};
check(W,40,4);check(W.map(w=>w.slice(1)),40,3);
const cols=[3,5,6,7,9,10], L=[];
for(let w=0;w<64;w++){
 let u=0, tail=cols.map((c,i)=>{if(w>>i&1){u^=c;return 1;}return 0});
 L.push([0,1,2,3].map(i=>u>>i&1).concat(tail));
}
check(L,64,3);check(L.map(w=>[...w,w.reduce((a,b)=>a^b)]),64,4);
```
