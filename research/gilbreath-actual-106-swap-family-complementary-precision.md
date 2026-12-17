# The actual span-106 swap supplies the even-precision companion of span 156

The [actual span-106 witness](https://github.com/eliottcassidy2000/math/blob/15c4218032f321b151275cad5f56ed1b783d4004/research/gilbreath-actual-consecutive-span-106-optimum.md) lies in the pair A=(2,4,5,q+5,3), B=(2,4,q+5,5,3), q=2^s and s≥2. The words preserve the full valuation triangle and have positive first drops at depths 2 and 3. This family passes the joint prime wheel exactly at **even** precision, complementary to the [span-156 odd-precision family](https://github.com/eliottcassidy2000/math/blob/109068effeed99a502bbb046c42525af4cba2686/research/gilbreath-actual-156-swap-family-even-precision-obstruction.md) for s≥3.

The minimum physical span in each orientation is 4q+76+2g:
```
s mod 12 :  0  2  4  6  8 10
A then B :  1  7  4 22  1  7
B then A :  1  7  4  7  1  7
```
At s=2 this recovers span 106. At s≡6 mod 12 reversing the same two windows saves **30 ordinary units**: the mod-7 allowed sets are {1,2,5} and {0,1,4}, respectively, while both placements require g≡7 mod 15. This is a minimum inside the named family. The s=2 witness does not imply actual occurrence at higher rungs.

The first fold rows are (2,1,q,q+2) and (2,q+1,q,2); the second are (1,q−1,2) and (q−1,1,q−2); then both give (q−2,q−3), then (1). This proves the full valuation match, the first drops, and exact top precision s. By the [overlap ceiling](https://github.com/eliottcassidy2000/math/blob/4aae3828dd828b30e397e149210be68c5b35006b/research/gilbreath-maximal-overlap-five-gap-first-drop-controls.md) start separation is at least three. At separation three the earlier fourth entry would have to be 2; at separation four the earlier last entry would have to be 2. Neither is possible. Hence we test an edge-disjoint join with a bridge half-gap g≥0, deleting any optional intermediate sites for the span test. Each half-window spans q+19. Its two chronologically ordered site sets meet the mod-3 test only for even s and g≡1 mod 3. The tests at 5,7,11 exhaust the remaining possible odd obstructions. The 60-exponent replay verifies both orientations with the actual mod-7 asymmetry retained.

```js
const P=[3,5,7,11], pref=w=>w.reduce((r,x)=>[...r,r.at(-1)+x],[0]), want=[1,null,7,null,4,null,22,null,1,null,7,null];
for(let s=2;s<62;s++)for(let flip=0;flip<2;flip++){
 const q=Number((1n<<BigInt(s))%1155n);
 let A=pref([2,4,5,q+5,3]), B=pref([2,4,q+5,5,3]);if(flip)[A,B]=[B,A];
 const g=Array.from({length:1155},(_,i)=>i).find(g=>P.every(p=>new Set([...A,...B.map(v=>v+A.at(-1)+g)].map(x=>x%p)).size<p));
 const expected=flip&&s%12===6?7:want[s%12];
 if((g??null)!==expected)throw Error([s,flip,g,expected]);
}
```
