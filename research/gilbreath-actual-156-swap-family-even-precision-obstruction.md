# The span-156 first-drop swap has an odd-precision gate

The [actual span-156 pair](https://github.com/eliottcassidy2000/math/blob/780e4a7297d041455e7b6fa48e214a2c9260f102/research/gilbreath-actual-first-drop-billion-short-spans-156-168.md) has half-gap words obtained from

    A=(2,6,q+7,7,3), B=(2,6,7,q+7,3), q=2^s, s>=3

at q=8. The swap keeps the full valuation triangle for every s>=3, but admits a prime wheel **only at odd s**. For even s neither word alone is admissible. For odd s the shortest disjoint bridge in this specific family gives ordinary span 4q+100+2g, where

    g=9   if s=3 mod 4,
    g=3   if s=1 mod 4 and s≠1 mod 3,
    g=63  if s=1 mod 12.

Here g is the positive half-gap between the two windows. Either order has the same wheel rule. At s=3, g=9 recovers the actual span exactly. This contrasts with the [168 scaffold](https://github.com/eliottcassidy2000/math/blob/9accb5b5f1c9ddea37c36b1f6c8cbe9e1da5255a/research/gilbreath-actual-168-swap-family-exact-wheel-and-span.md), which survives at s=0 mod 4 with a different first-drop pair.

**Folds.** The first fold rows are (4,q+1,q,4) and (4,1,q,q+4); the second are (q−3,1,q−4) and (3,q−1,4). For q>=8 the third row is identical (q−4,q−5), and the fourth is (1). Compared entrywise each changed coordinate has the same exact 2-adic valuation; in particular q−4 and 4 both have valuation 2. The first positive strict drops are depths 3 and 2. The precision is exactly s because the change in the top row is q.

**Wheel.** Each half-span is q+25. For 12 required sites it is enough to check 3,5,7,11, with parity handled by doubling the half-offsets. Mod 3, q=1 makes a word cover all residues; q=2 allows the union precisely when g=0 mod 3. For odd s, mod 5 gives g=3 mod 5 when s=1 mod 4, and g in {0,2,4} mod 5 when s=3 mod 4. Mod 7 is unrestricted unless q=2, when g must lie in {0,1,2} mod 7. Mod 11 imposes no restriction. Each table entry follows by comparing the two six-point prefix-sum lists, and the short replay below verifies it independently in both orders. In the exceptional s=1 mod 12 case the first candidates satisfying mod 3 and 5 are 3,18,33,48,63, with residues 3,4,5,6,0 mod 7, so only the last works.

```js
const ps=[3,5,7,11], pref=w=>w.reduce((a,x)=>[...a,a.at(-1)+x],[0]);
for(let s=3;s<63;s++)for(let flip=0;flip<2;flip++){
 const T=ps.map(p=>{
  const q=Number((1n<<BigInt(s))%BigInt(p));
  let A=pref([2,6,q+7,7,3]),B=pref([2,6,7,q+7,3]);
  if(flip)[A,B]=[B,A];
  return Array.from({length:p},(_,g)=>g).filter(g=>
    new Set([...A,...B.map(x=>x+A.at(-1)+g)].map(x=>x%p)).size<p);
 });
 let g=Array.from({length:1155},(_,i)=>i+1)
   .find(g=>ps.every((p,j)=>T[j].includes(g%p)));
 let expected=s%2===0?undefined:s%4===3?9:s%3===1?63:3;
 if(g!==expected)throw Error([s,flip,g,expected]);
}
```

The 60 consecutive exponents exhaust the joint order of 2 at the tested primes. This optimizes the placement of these two named words, not the global admissible span, and does not establish a second actual prime occurrence.
