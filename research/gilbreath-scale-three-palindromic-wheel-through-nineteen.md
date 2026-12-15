# A scale-three sharp tent at prime width parameter 173 survives every wheel through 19

The [231/195 prefix exclusions](https://github.com/eliottcassidy2000/math/commit/5fd0e0a39e218c4e8f2295aad44a65b3ee2a2b19) leave only powers of three as prime-power scales at sufficiently large widths. This note gives a literal **scale-three** width-sharp sign word at q=173 whose 350 labels avoid every prime up to 19. It is not an admissible full prime tuple: the same shape fails at 23, regardless of translation and first label (indeed also at 29,31,41).

## Half-walk reflection identity

Normalize scale to 1 modulo the active wheel M, initial label to 1 and the translation to 0. Start with two zero heights and follow signed increments +/−1,…,+/−q. Let (z) be the last (central) height and (t) the label after crossing that central half-gap. Reflect the height list around the central height, so that the descending signs are the opposites of the rising signs in reverse order. The full label list is then symmetric about (t-z): corresponding left and right labels sum to (2(t-z)). Therefore the *one* endpoint equation t=z mod M makes the reflected labels negatives of the original, preserving units. All label tests up to the center and this endpoint equation concern the same half-walk; no matching of independent sign words is used.

For `M=5·7·11·13·17·19=1616615`, choose the hexadecimal rising sign mask
`1b809c5cc986099f674999f7022ef88a53bfd2641c06`
with low bit first and bit 1 meaning positive. Direct recurrence gives units on the entire half-walk and t=z mod M. To lift to positive half-gaps, replace every height v in the reflected list by 3(M+v), and use first label 3+2M. This has true scale 3 and a positive minimum half-gap 4,846,095. The first label is odd and a unit mod 3; every gap step is divisible by 3. On each active prime the lifted labels are 3 times the normalized labels. The second-fold profile is 173 copies of 3, then zero, then 173 more copies of 3.

## Replay

```js
const q=173,M=1616615,B=0x1b809c5cc986099f674999f7022ef88a53bfd2641c06n;
const z=[0,0];
for(let i=1;i<=q;i++) z.push(z.at(-1)+(B>>BigInt(i-1)&1n?i:-i));
const zfull=z.concat(z.slice(0,-1).reverse()),H=zfull.map(v=>3*(M+v)),a=[3+2*M];
for(const h of H)a.push(a.at(-1)+2*h);
const fold=v=>v.slice(1).map((x,i)=>Math.abs(x-v[i]));
if(a.length!==350||Math.min(...H)!==4846095||a.at(-1)-a[0]!==3385191804||
   fold(fold(H)).join()!==[...Array(q).fill(3),0,...Array(q).fill(3)].join())throw Error('shape');
if(![2,3,5,7,11,13,17,19].every(p=>a.every(x=>x%p)))throw Error('wheel');
for(const p of [23,29,31,41])for(let m=0;m<p;m++){
 let x=0,S=new Set([0]);for(const h of zfull){x=((x+2*(m+3*h))%p+p)%p;S.add(x)}
 if(S.size!==p)throw Error('claimed obstruction');
}
```

The mask was found by a bounded half-walk search, but the displayed witness and scratch replay need no search. The result rules out deriving a uniform no-scale-three obstruction for all q≥140 from these eight primes alone. It leaves open higher-wheel compatibility, and does not assert one prime among these labels.
