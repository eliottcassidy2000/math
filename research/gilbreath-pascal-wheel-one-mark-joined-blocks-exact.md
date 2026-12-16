# Joining Pascal blocks costs one more residue on a one-mark wheel

Fix an odd prime p. Normalize a unit filler to 1. Let R≥4 be a dyadic period, repeated k≥2 times in each block; every period has one marked gap in the same position. Two consecutive blocks, with distinct marked gap residues and a **single common walk of cumulative addresses**, can avoid zero modulo p exactly when **R+k≤p**. With independently restarted blocks the [prior criterion](https://github.com/eliottcassidy2000/math/blob/9e7a3e37dc0f47b7c70b66d6ad8f5e146f1dae6e/research/gilbreath-pascal-wheel-one-mark-exact-quadratic-construction.md) allows R+k≤p+1. The difference is the actual shared boundary, not an extra assumption about primality.

## Shared boundary and a matching construction

Write j for the number of filler gaps before the mark in a period. Around any internal period boundary the previous suffix has R−1−j filler gaps and the following prefix j. Thus if its address is x the cumulative addresses include the entire interval [x−(R−1−j), x+j] modulo p. At the seam between the two letters this remains true: those gaps are filler on both sides. If the returns are T and V, they differ, so one is nonzero. A nonzero first return gives k boundary centers T,2T,…,kT including the seam. A nonzero second return gives k centers kT,kT+V,…,kT+(k−1)V. Either way the union contains R+k−1 residues or the whole field, whichever is smaller. To see it, translate one interval by successive nonzero generator steps; any proper nonempty set strictly grows on adding its translate. Avoiding zero consequently requires R+k−1≤p−1.

Conversely put each mark first (j=0), pick the two returns T=1 and V=0, and concatenate the blocks in that order. These correspond to different marked gap residues, and can be lifted to genuinely positive gap sizes (or positive even sizes since p is odd). The cumulative address set before translating the initial start is exactly the interval [2−R,k], reduced mod p: the full border intervals centered at 1,…,k cover it, the initial address 0 lies within, and the final partial run is contained in the interval at k. If R+k≤p the interval omits a residue; translate once to make that residue zero. All period returns and boundary positions are unchanged. The two marked residues can be encoded by two source letters distinct mod p and a common nonzero scale.

More generally for a nonwrapping Pascal mask with period H and border filler length L, if the two blocks each repeat N≥2 times, the same seam adds one translation compared with independent starts. Provided the filler is nonzero and the two letters differ mod p, at least one return is nonzero. A legal joined pair satisfies **N≤p−L−1**, whereas the [independent-start border bound](https://github.com/eliottcassidy2000/math/blob/36dd173639ca9da15c34a9dcf2d2eeaedbcf3791/research/gilbreath-pascal-mask-two-block-prime-wheel-sharper-cutoff.md) gives N≤p−L. The one-mark case attains the joined bound.

This connects the residue-tree border rule to a real adjacency constraint on a prospective prime-gap template. It does not realize these templates on consecutive primes and does not constrain every interior prime triangle or the left edge at 2.

## Exact wheel check

The replay exhausts returns and the mark position at the two threshold values for every odd prime through 101. It checks residues, not primality of any proposed gap endpoints.

```js
function prime(p){for(let i=2;i*i<=p;i++)if(p%i===0)return false;return p>1;}
function possible(p,R,k) {
 const all=(1n<<BigInt(p))-1n;
 for(let j=0;j<R;j++){
  const vals=[];
  for(let T=0;T<p;T++){
   let x=0,mask=1n;
   for(let z=0;z<k*R;z++){
    x=((x+(z%R===j?T-R+1:1))%p+p)%p; mask|=1n<<BigInt(x);
   }
   if(mask!==all)vals.push([T,mask]);
  }
  for(const [T,a] of vals) for(const [V,b] of vals) if(T!==V) {
   const s=BigInt(k*T%p);
   if((a|(((b<<s)|(b>>(BigInt(p)-s)))&all))!==all)return true;
  }
 }
 return false;
}
for(let p=5;p<=101;p+=2)if(prime(p))for(let R=4;R<p;R*=2){
 const k=p-R;
 if(possible(p,R,k+1))throw Error("bad upper cutoff");
 if(k>=2&&!possible(p,R,k))throw Error("bad construction");
}
```
