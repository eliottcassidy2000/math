# Four-slot collisions in actual strong tournaments

Extending [Gauss's two- and three-slot collisions](gauss-chan-pak-actual-single-palette-collisions.md), the exact four-slot count does not determine the number H of Hamilton paths. Use that note's word convention: all arcs go forward except j→0 if the j-th bit is 1. Both endpoints of every word below enforce strong connectivity (first bit 0, last bit 1).

| Order | Word A | Word B | Shared F(4) | H(A), H(B) | Gap |
|---:|---|---|---:|---:|---:|
| 22 | 001001100101001000101 | 001001101100101000101 | 606569605491840 | 1130715, 1130235 | 480 |
| 23 | 0010111111111001010101 | 0011101110010110001101 | 2832606204492040 | 2269975, 2233195 | 36780 |

Even when order is given to the decoder, a *universal modulus* through which it can recover H from F(4) must divide gcd(480,36780)=60. The universal odd-cycle relation gives F(4) ≡ 4^n H mod 15, and H is odd, so modulus 30 is guaranteed. This leaves just **30 versus 60** for the strongest all-orders modulus. The two gaps occur in different orders: they do not give a fixed-order gcd of 60.

The exact word census found no unequal-H collision for four slots through order 21, nor at order 24, and no unequal-H collision for five slots through order 23; these are results only for the stated one-vertex-backward family. The modulus conclusion only uses the two displayed pairs.

## Independent witness replay by odd-cycle lengths

All nontrivial directed cycles meet vertex 0. For each 0-before-1 pair of positions, count a directed cycle of odd length r+3 for each even-sized r-subset of the intervening vertices. A selected cycle contributes 2k times k raised to the number of remaining vertices to F(k), so no Hamilton enumeration is needed after counting cycles by length.

```js
function F(word,k){
 const n=BigInt(word.length+1), q=BigInt(k);
 const cycles=Array(Number(n)+1).fill(0n);
 for(let i=0;i<word.length;i++)for(let j=i+1;j<word.length;j++)
  if(word[i]==='0'&&word[j]==='1'){
    let bin=1n;
    for(let r=0;r<j-i;r++){
      if(r%2===0)cycles[r+3]+=bin;
      bin=bin*BigInt(j-i-1-r)/BigInt(r+1);
    }
  }
 return q**n+2n*q*cycles.reduce((s,t,l)=>s+t*q**(n-BigInt(l)),0n);
}
for(const [a,b,f,h1,h2] of [["001001100101001000101","001001101100101000101","606569605491840","1130715","1130235"],["0010111111111001010101","0011101110010110001101","2832606204492040","2269975","2233195"]]){
 if(String(F(a,4))!==f||String(F(b,4))!==f||String(F(a,1))!==h1||String(F(b,1))!==h2)throw Error('witness');
}
```

The census streams all 0...1 words, maintaining the list of zero positions. Appending a 1 adds one contribution for each preceding zero: at distance d the increment in F(k) is k^(n−d−1)[(k+1)^(d−1)+(k−1)^(d−1)]. Hash the resulting exact integer against H. The examples and modular obstruction are unconditional; neither is a prescribed-count realization.
