# A shared mod-13 veto for the nine-step square rival on both square-drop orbits

Use the two seed progressions from the [complete square-chord/square-drop reduction](https://github.com/eliottcassidy2000/math/blob/e027ed462771fd44874fd7852e693527fffa7f92/research/collatz-earliest-square-chord-square-drop-two-pell-orbits.md), in that notation n=16m−1, drop d²=(81m−1)/8, and marked landing y=(81m−1)/4. The [nine-step fresh word](https://github.com/eliottcassidy2000/math/blob/a06f032f164d0701a114ed57ad8620af8ea79cf3/research/littlewood-collatz-even-root-shortest-square-rival-nine.md) `101111101` inverts y to `s=(128m−45)/27`. Whenever integral and positive it is strictly below n. But **s is never square on either square-drop progression**.

The two starts in the (U,V) coordinates of the square-drop proof are (98080023079498,5759457268275) and (4634258,272133). Both have U≡5 mod 13, hence d=U/58≡3 mod 13. Their common step is (579+34√290)⁶, which is exactly 1 in (ℤ/13)[√290]. Thus every point on either sequence has m=(8d²+1)/81≡7 mod 13. Its nine-step source is then 6 mod 13, a nonsquare. The denominator 27 is a unit here, so this constrains every integral occurrence of the word, without choosing a separate ternary phase.

This excludes the one named word, not every mixed reverse word. The first-hit square chord and square drop still hold; the smaller ordinary one-hop source is unchanged.

```js
let a=1n,b=0n; for(let j=0;j<6;j++)[a,b]=[(579n*a+9860n*b)%13n,(34n*a+579n*b)%13n];
if(a!==1n||b!==0n)throw Error("unit phase");
const S=new Set(Array.from({length:13},(_,i)=>BigInt(i*i%13)));
for(const U of [98080023079498n,4634258n]){
  const d=U/58n,m=(8n*d*d+1n)/81n;
  const forced=((128n*m-45n)%13n+13n)%13n; // 27≡1 mod 13.
  if(U%58n||(8n*d*d+1n)%81n||d%13n!==3n||m%13n!==7n||forced!==6n||S.has(forced))
    throw Error("square-source veto");
}
```
