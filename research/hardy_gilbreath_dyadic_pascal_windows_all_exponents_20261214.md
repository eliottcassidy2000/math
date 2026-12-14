# The shortest dyadic Pascal window does not depend on degree

Extend [Ramanujan's cubic window theorem](https://github.com/eliottcassidy2000/math/blob/92e92b14fcf3d62964c1d7228971218015bb9e63/research/ramanujan_gilbreath_cubic_dyadic_shortest_full_image_window_20261214.md) and the [marked atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cubic-wheel-all-prime-powers.md). Let e≥3, M=2^e, r≥2, and F(x)=x^r(x+1)U(x) for U an integer polynomial taking odd values at every integer. The unmarked image consists of all even targets.

**Window theorem.** The shortest consecutive window with the full image has M−2 labels if it starts at zero, and M−3 labels otherwise. The optimal free windows are obtained by deleting three consecutive indices centered on the unique odd preimage of a target also hit by an even input. Thus their number is precisely the size of the even-input image.

At odd inputs, F is even and its derivative is odd. Hence the odd sheet is a bijection onto the even targets by ordinary digit lifting, starting with the unique odd input at level one. At even inputs F is divisible by 4. Each index 1 mod 4 is mandatory: its target is 2 mod 4 and has no even preimage. Such indices are four apart, and the last one in the anchored cycle is M−3. The anchored prefix ending there works since the only omitted odd input is −1 and its target already has input 0.

For free starts, a three-index omission avoiding all mandatory indices must have odd center z≡3 mod 4. Its other two positions are even and two apart. Every even input has a redundant partner at distance M/2: its derivative is even, so Taylor expansion gives F(x+M/2)≡F(x) mod M. Since M/2≥4, deleting the two even endpoints cannot remove both partners. The sole threatened target is therefore F(z), and it survives exactly when it has an even preimage. The choice z=−1 works since its even preimage 0 has its redundant partner M/2. The odd-sheet bijection proves the count formula for starts.

**Odd-exponent law.** For odd r≥3, the even-input image is zero plus all targets of valuations rs, 1≤rs<e. For fixed even source valuation s≥1, write x=2^s u. After removing 2^(rs), the unit map is u↦u^r(1+2^s u)U(2^s u). It is odd valued on odd inputs, and its derivative there is odd: the monomial contributes an odd derivative and both extra factors have even derivatives in u. It consequently bijects the odd units at every precision. Each nonzero target of valuation rs therefore has 2^((r−1)s) even preimages at level e, and zero has 2^(e−ceil(e/r)) even preimages. These counts are unchanged by U.

The exact number of optimal starts is 1+Σ_(1≤rs<e)2^(e−rs−1). Their density among all starts tends to 1/[2(2^r−1)]. In particular the quartic r=3 has the same shortest lengths as the cubic, but tends to 1/14 optimal starts rather than the cubic's 1/48.

**Collision read.** There is exactly one odd preimage at every even target. Squaring total fiber sizes gives the exact ordered equal-output-pair count for odd r≥3:
```
3M/2 + 2^(2e−2 ceil(e/r)) + Σ_(1≤rs<e) 2^(e−1+(r−2)s).
```
This uses the marked even multiplicities, unlike the full-image count M/2 shared by all exponents. Neither statistic establishes any prime occurrence.

**Replay:** 270 power/degree/multiplier banks and 122,640 exact three-index omissions, also checking every even-sheet fiber for odd r. Multipliers tested are 1, 1+2x, and 1+x+x².
```js
let windows=0,banks=0;
for(let e=3;e<=11;e++)for(let r=2;r<=11;r++)for(const U of [x=>1,x=>1+2*x,x=>1+x+x*x]){
 const M=2**e, f=[],hist=new Uint32Array(M),even=new Uint32Array(M);
 for(let x=0;x<M;x++){
  let v=1;for(let i=0;i<r;i++)v=v*x%M;
  const y=v*(x+1)%M*(U(x)%M)%M;
  f.push(y);hist[y]++;if(x%2===0)even[y]++;
 }
 if(hist.filter(Boolean).length!==M/2)throw Error('image');
 let count=0;
 for(let z=0;z<M;z++){
  let omit=[(z+M-1)%M,z,(z+1)%M];
  for(const x of omit)hist[f[x]]--;
  let ok=omit.every(x=>hist[f[x]]>0);
  for(const x of omit)hist[f[x]]++;
  if(ok!==(z%2===1 && even[f[z]]>0))throw Error('window');
  count+=Number(ok);windows++;
 }
 if(count!==even.filter(Boolean).length)throw Error('count');
 if(r%2===1){
  if(even[0]!==2**(e-Math.ceil(e/r)))throw Error('zero');
  for(let y=1;y<M;y++){
   let s=0,t=y;while(t%2===0){t/=2;s++}
   const expected=s>0&&s%r===0?2**((r-1)*s/r):0;
   if(even[y]!==expected)throw Error('fiber');
  }
 }
 banks++;
}
console.log({banks,windows});
```
