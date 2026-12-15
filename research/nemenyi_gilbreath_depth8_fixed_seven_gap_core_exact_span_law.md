# Two moving edges give an exact depth-eight span law

The [actual depth-eight exception](https://github.com/eliottcassidy2000/math/blob/e12eedeae2ab3de7009c810d024b726268f3e9a1/research/ramanujan_gilbreath_depth8_first_consecutive_prime_six.md) has half-gap word (9,1,2,3,1,3,2,1,3). Freeze only the middle seven half-gaps (1,2,3,1,3,2,1), and let the two end half-gaps be x and y, positive multiples of three. This preserves the ordered 2212211211 chart. In this whole two-parameter family the normalized depth-eight apex is **|x−y|**, and there is an exact closed formula for the least admissible half-span at every prescribed multiple-of-three height.

## Why the middle cancels

The common interior is a palindrome. Its exposed-edge heights before the final encounter are (1,1,0,1,0,0,0), read inward from either end. An incoming x≥3 pays precisely three units to reach the last step (the absolute values can all be evaluated by subtraction); the other end similarly reaches y−3. Their meeting gives |x−y|. This cancellation uses the whole fixed middle, not just its parity.

The eight interior prime offsets measured from the first interior point are
`0,2,6,12,14,20,24,26`. The other two offsets are −2x and 26+2y. For the interior alone the allowed translations are 2 mod 3, 2 mod 5, and 3 or 6 mod 7. Oddness fixes the mod-two translation. With x,y multiples of three there is no additional mod-three constraint. Mod five excludes x≡1 and y≡1. Mod seven, the translation 3 is forbidden if x≡5 or y≡3, and the translation 6 is forbidden if x≡3 or y≡5. Thus the pair is admissible precisely when
```
x,y are both different from 1 mod 5,
and (x,y) is neither (3,3) nor (5,5) mod 7.
```
No larger prime can cover every translation of ten offsets.

## Exact minimum

Given target apex 3m with m≥0, write the smaller end as 3a and the larger as 3(a+m). The admissible minimum half-span is
```
S(m) = 13 + 3m + 6 A(m)
A(m) = 1  if 7 does not divide m and m != 1 mod 5
       3  if 7 does not divide m and m == 1 mod 5
       3  if 7 divides m and m != 4 mod 5
       5  if 7 divides m and m == 4 mod 5.
```
Indeed mod five forbids a=2 and a+m=2, with both equalities interpreted mod 5; mod seven imposes nothing when 7 does not divide m, and otherwise excludes a=1 or 4 mod 7. The displayed least positive a follows by testing 1 through 5. For example, normalized heights 0,3,6,9,12 have minimum half-spans 31,34,25,28,31 within this fixed interior. The full chart admits zero at half-span 28 by **changing the interior**, so this is not a replacement for the all-word census. On the subfamily x=3, the possible nonzero six-divisible apices are exactly 6k with k≥1, k not congruent to 3 mod 5, and 7 not dividing k. A larger endpoint does not remove those congruence vetoes.

## Actual primes versus admissible placements

The example of height 6 at half-span 25 is realized by actual consecutive primes. For every other height and every allowed minimizing pair, **Dickson's prime-tuple conjecture would give infinitely many consecutive realizations**: first choose the admissible translation modulo 210, then force each unmarked even offset to be composite using a different auxiliary prime greater than the full span (and greater than 10). No such auxiliary prime also divides a designated label. The ten resulting affine forms on the constrained progression are admissible: primes in the progression modulus are avoided by construction and any other prime exceeds ten. This is conditional, and says nothing about a first-column height at the prime 2.

## Finite replay of the wheel algebra

```js
const mid=[1,2,3,1,3,2,1], o=[0,2,6,12,14,20,24,26];
const F=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const apex=(x,y)=>{let a=[x,...mid,y];while(a.length>1)a=F(a);return a[0];};
function admissible(x,y){
 const z=[...o,-2*x,26+2*y];
 return [2,3,5,7].every(p=>Array.from({length:p},(_,i)=>i).some(i=>z.every(t=>(t+i)%p!==0)));
}
const rule=(x,y)=>x%5!==1&&y%5!==1&&!(x%7===y%7&&[3,5].includes(x%7));
function A(m){return m%7===0?(m%5===4?5:3):(m%5===1?3:1);}
for(let a=1;a<=35;a++)for(let b=1;b<=35;b++){
 const x=3*a,y=3*b;
 if(apex(x,y)!==Math.abs(x-y)||admissible(x,y)!==rule(x,y))throw Error(a+","+b);
}
for(let m=0;m<35;m++)if([1,2,3,4,5].find(a=>admissible(3*a,3*(a+m)))!==A(m))throw Error("minimum "+m);
```
