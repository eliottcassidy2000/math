# Exactly one near-maximal collar at powers of two, and m just below them

For the [signed first-contact budget](https://github.com/eliottcassidy2000/math/blob/384bac3ae617c00630a5556f3d373090ecfb2106/research/gilbreath-two-long-gaps-first-contact-aperiodic-pascal-syndrome.md), a binary collar of width n has maximum drive difference n−1. The next possible value is n−3. Its **exact multiplicity** is 1 at n=2^m and m at n=2^m−1, for m≥3. Thus at widths 7,15,31,63,127,255 the multiplicities are 3,4,5,6,7,8, whereas the very next widths each have just one. Reflection gives the corresponding negative shell. This concerns binary collars and first contact, not a prime-gap realization.

## Two edge pulses

XOR the input collar with the pulse at its leftmost site. By Pascal linearity, deficit from the maximum is now the total Hamming weight of the two edge words, excluding the common apex. At deficit two and n≥4, the weights must be one and one: if an edge vanishes, the sole allowed input bit is the opposite endpoint, which contributes either zero or n−1 to the other edge. Let the single pulses be at rows t,s (0≤t,s≤n−2). The left and right triangular inversions are involutions over F₂. Hence they prescribe the same interior precisely when
`[t is a bit-subset of i] = [s is a bit-subset of n−1−i]`, 1≤i≤n−2.
The exterior bits are then uniquely prescribed by their own edge. Write f_t(i) for the bit-subset indicator.

At n=2^m let M=n−1, an all-ones mask. If t or s is zero, equality on the interior forces both zero. Otherwise the interior sets are the strict upper cylinder containing t and the strict lower cylinder avoiding s. Testing i=t forces t and s disjoint. For any bit in s, toggling it on in t must already reach M (otherwise the two indicators disagree). Thus s is a singleton and t its complement; symmetry makes t a singleton too. That is possible only for m=2. So for m≥3 only t=s=0 survives.

At n=2^m−1, reflection preserves parity. The indices t,s must have the same parity: different parities would give a nonempty interior pulse pattern on the even slice from only one side. If both are even, their even slice reduces to the just-proved problem at width 2^(m−1), with endpoint omission. For m≥4 this forces both zero; at m=3 the two exceptional nonzero solutions at width four fail on the odd slice, which includes its endpoints. If both are odd, the odd slice reduces to the **full** interval of width 2^(m−1)−1. An index equal to the last index of the full interval cannot match: its last bit is one, so the opposite index would have to be zero, whose indicator is constant. For the remaining indices, by induction its interior solutions are t'=s'=2^j−1; they also satisfy the endpoints, since for j≥1 the terminal index 2^(m−1)−2 is even. The zero pair also satisfies the endpoints. Doubling these indices and adding one gives exactly t=s=2^j−1 for 1≤j≤m−1. For the full-interval base comparison at width three, the two remaining indicator strings are 111 and 010; both are palindromes, and comparing them against each other fails at the endpoints. Thus exactly (0,0) and (1,1) survive this full-interval comparison. The theorem does not assert this count for the endpoint-omitting width-three problem. The full list at width 2^m−1 therefore has m pulse pairs.

## Low-deficit replay without enumerating 2^n collars

For deficit at most D, at least one edge has at most floor(D/2) ones. Enumerate just those pulse sets, invert the left edge, try the two possibilities for the omitted far input bit, and evaluate the right edge. Reflect unequal edge weights rather than enumerating them twice. This also verifies finite farther-shell counts when desired.

```js
function nearTop(n,D){
 const a=Array(n).fill(0n), bits=Array.from({length:n},(_,i)=>1n<<BigInt(i));let mask=bits[n-1]-1n;
 // inverse of the left Pascal edge, one column per chosen edge position
 for(let j=0;j<n-1;j++)for(let i=j;i<n-1;i++)if((i&j)===j)a[j]|=bits[i];
 const v=Array(n).fill(0n);
 for(let j=0;j<n;j++)for(let t=0;t<n-1;t++)if(((n-1-j)&t)===n-1-j)v[j]|=bits[t];
 function indexOf(x){let i=0;while(!(x&1n)){x>>=1n;i++;}return i;}
 const H=Array(D+1).fill(0);
 function visit(start,k,R){
  for(const X of [R,R^v[n-1]]){let w=0;for(let x=X&mask;x;x&=x-1n)w++;if(k+w<=D&&k<=w)H[k+w]+= k===w?1:2;}
  if(k===Math.floor(D/2))return;
  for(let j=start;j<n-1;j++)visit(j+1,k+1,R^rightOfA[j]);
 }
 const rightOfA=a.map(x=>{let y=0n;for(;x;x&=x-1n)y^=v[indexOf(x&-x)];return y;});
 visit(0,0,0n);return H;
}
for(let m=3;m<=10;m++){
 if(nearTop(2**m,2)[2]!==1||nearTop(2**m-1,2)[2]!==m)throw Error("second shell");
}
```
