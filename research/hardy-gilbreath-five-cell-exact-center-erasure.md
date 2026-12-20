# Exact center erasure for a five-cell Gilbreath block

[Parmenides's four-row shared-center bound](https://github.com/eliottcassidy2000/abstract-structures/blob/584e70dfb77a22368e1417c56c136d0aa26ede68/abstract-concepts/gilbreath-shared-center-eight-widened-gaps.md) shows that matching the two reflected pairs erases the middle height. That is sufficient but not necessary, even over the reals. Over the integers there is an additional, genuinely discrete family.

Let a,b,d,e be nonnegative integers and reverse the tape if needed so b≤d. Set u=b+|a-b|, v=d+|e-d|. The apex of (a,b,c,d,e) is zero for every nonnegative **integer** c exactly when u=v and at least one of the following holds:

1. b=d (the reflected pairs agree);
2. u=d≥2b;
3. d=b+1 and 2b≤u≤b+2.

For nonnegative **real** c, only the first two cases suffice. The statement concerns local erasure, not the global prime-2 wall.

## Proof

The depth-two row is X,Y,Z with X=||c-b|-|a-b||, Y=||c-b|-|c-d||, and Z=||c-d|-|e-d||. The apex vanishes iff X=Z or X+Z=2Y. For sufficiently large c the latter is impossible and the former requires u=v. If b=d this is sufficient. Otherwise write h=d-b>0 and l₁=2b-u, l₂=2d-u, so l₂-l₁=2h.

On c≥d the two outer entries agree. On 0≤c≤b the middle entry is h and the outer entries are |c-l₁| and |c-l₂|. The vanishing condition there is exactly c∈[l₁,l₂] (the equality of outer entries occurs at their midpoint, already in this interval). In particular c=0 and c=b force l₁≤0 and l₂≥b, which also suffice on the entire lower region.

If u=d, the outer entries agree on [b,d] as well, and the lower condition reduces to d≥2b. Now assume u>d. In b<c<d the outer entries are u-c and |c-l₂|, and they never agree. Taking c=b+t, the sum condition becomes
- h-t=|2t-h| if c≤l₂;
- u-d=|2t-h| if c≥l₂.

Sufficiently small positive real t fails either equation. For integer h≥2, t=1 fails the first equation; for the second, c≥l₂ forces u-d=d-l₂≥h-1>h-2=|2-h|. If h=1 there are no interior integers, so exactly the lower condition remains: 2b≤u≤2d-b=b+2. This proves both versions.

## Consecutive-prime census and example

On the 78,492 consecutive six-prime windows starting at 3 or later and ending below 1,000,000: 1,070 matching pairs, 134 unmatched erasures valid for all real middle heights, and 197 additional integer-only erasures. The first integer-only window starts at 17: (17,19,23,29,31,37) gives half-gaps (1,2,3,1,3). Replacing the middle half-gap by any nonnegative integer gives apex zero; replacing it by 3/2 gives apex one. This is a lattice effect, not an equality of reflected pairs. The criterion was additionally checked on all 34,816 ordered nonnegative outer quadruples of height at most 15 (b≤d), testing every integer center from 0 to 100.

Going up the staircase: the reflected-pair error bound remains useful for upper bounds, but its zero set misses these exact erasures. Case 2 cancels in the other branch X+Z=2Y; case 3 works because a failing real interval falls between successive integer centers. A streaming certificate can use this criterion whenever it knows the four frame values without reading the center.

```js
const M=1000000,S=new Uint8Array(M+1),p=[];
for(let k=2;k<=M;k++)if(!S[k]){
 p.push(k);for(let j=k*k;j<=M;j+=k)S[j]=1;
}
const counts={reflected:0,realNonreflected:0,integerOnly:0},first={};
for(let j=1;j+5<p.length;j++){
 const g=Array.from({length:5},(_,i)=>(p[j+i+1]-p[j+i])/2);
 let [a,b,c,d,e]=g;if(b>d)[a,b,d,e]=[e,d,b,a];
 const u=b+Math.abs(a-b),v=d+Math.abs(e-d);if(u!==v)continue;
 const t=b===d?"reflected":u===d&&u>=2*b?"realNonreflected":d===b+1&&u>=2*b&&u<=b+2?"integerOnly":null;
 if(t){counts[t]++;first[t]??={g,primes:p.slice(j,j+6)}}
}
console.log({counts,first,windows:p.length-6});
```
