# All-wheel admissible cold-sign growth exceeds 1.214

[Weil's four-position grammar](https://github.com/eliottcassidy2000/math/blob/20f9391cbdf358d445d15bec85adb273077c7712/research/weil_gilbreath_all_prime_cold_sign_entropy_four_positions_20261214.md) gives base 2^(1/4)≈1.1892 using a common primorial drift. A larger admissible palette gives an exact lower certificate **strictly above 1.214**. This is the all-prime admissible sign language with no fixed cap, not a density or occurrence result on actual consecutive primes. For comparison [Lagrange's wheel-through-13 bound](https://github.com/eliottcassidy2000/math/blob/deae40c54336f82e6f572ff4285d613f43f9d4d7/research/gilbreath_cold_sign_wheel_integer_weights_20261214.md) gives upper base 1.229672.

Take the correction palette
```
C = {6,7,9,10,12,16,21,25,27,30,34,37,39,40,42,45,49,51,52,54,55}.
```
In the second-order signed graph (a,b)↦(b,2b−a±1) restricted to C, the return count at hub (54,55) after 400 steps is exactly
```
N = 4950261688931745451484088134312200
```
and the integer inequality N·500^400>607^400 holds. Concatenate arbitrary 400-step returns; they need not be first returns because the lengths of the concatenated blocks are fixed. Each sign word determines the positions from the common hub, so the count is N^m at length 400m. The final cold state is again (54,55); append 52, which is allowed in C and makes the final change exactly −4 instead of ±1 in half-gap units.

For each length choose the *same* odd primorial P through 400m+3 and lift corrections c_i to raw label positions 2(Pi+c_i−c_0). The full gaps are positive, begin at 2(P+1), have cold comparisons of magnitude two, and have a first hot half-height four at the append. For small odd primes 3,5,7,11,13,17,19 the palette respectively misses residues 2,3,1,2,5,2,0, and for any p>21 the palette size already leaves a hole. For p at most the number of labels the drift drops out, so the palette guarantees a hole for the full word. Larger p cannot be filled by so few labels. All finite words are therefore admissible; for lengths between multiples of 400 keep arbitrary completed blocks and extend by a prefix of any one fixed return loop. This proves the lower exponential growth bound across all large lengths. The cost is still an exponentially large gap scale.

```js
const C=[6,7,9,10,12,16,21,25,27,30,34,37,39,40,42,45,49,51,52,54,55];
const P=[3,5,7,11,13,17,19],H=[2,3,1,2,5,2,0];
if(P.some((p,i)=>C.some(c=>c%p===H[i])))throw Error('wheel');
const G=C.flatMap(a=>C.map(b=>[a,b])),m=new Map(G.map(([a,b],i)=>[a+','+b,i])),h=m.get('54,55');
const A=G.map(([a,b])=>[-1,1].map(s=>m.get(b+','+(2*b-a+s))).filter(x=>x!==undefined));
let dp=G.map((_,i)=>i===h?1n:0n);
for(let j=0;j<400;j++)dp=A.map(S=>S.reduce((s,i)=>s+dp[i],0n));
if(dp[h]!==4950261688931745451484088134312200n||dp[h]*500n**400n<=607n**400n)throw Error('return bound');
```
