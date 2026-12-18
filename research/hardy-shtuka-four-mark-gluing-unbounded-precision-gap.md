# A four-mark Smith seam with an unbounded gluing-cost gap

The [marked polynomial gluing example](https://github.com/eliottcassidy2000/math/blob/69408cadf822e413f1efbef0939299dcc872edd2/research/absolute-shtuka-marked-polynomial-gluing-smith-seam.md) extends with an unbounded gap, not just by multiplying its two charts by a common power of 2.

Fix s≥2 and c=2^s. Use charts A=(0,c), B=(2c,(3+4t)c), t≥0. For each fixed s, all charts agree as ordered labels modulo 2^(s+2). Their two internal edge valuations are s and the four cross valuations are (s+1,s,s,s+1), in the same order. Thus their overlap length is always 4s+2.

In the basis (1,T) modulo P=T²−cT, multiplication by Q=(T−2c)(T−(3+4t)c) is lower triangular, with diagonal 2(3+4t)c² and (2+4t)c², and lower-left coefficient −4(1+t)c. Both diagonal valuations are 2s+1. Consequently the first and second Smith exponents are
```
u = min(2s+1, s+2+v₂(t+1)),
v = 4s+2−u.
```
Every u from s+2 to 2s+1 occurs: take t=2^j−1 for 0≤j≤s−1. The least exponent that clears all compatibility obstructions ranges from 2s+1 to 3s. The valuation tournament and the index therefore miss up to s−1 bits, even though the boards agree through s+2 bits. The original example is exactly s=2 with t=0 and 1.

## Sharp measurement precision

Within this family, 2s+1 bits of the fourth marked address suffice to determine the overlap unambiguously: the unknown linear coefficient is that address plus a known integer, and its valuation is only needed below 2s+1. Precision 2s is not enough. Compare t=2^(s−2)−1 and t=2^(s−1)−1: the fourth addresses differ by precisely 2^(2s), but the first Smith valuations are 2s and 2s+1. Their largest exponents differ by one. More generally at each intermediate precision k∈[s+2,2s+1], a nonzero linear coefficient mod 2^k fixes the result; if it vanishes mod 2^k, all values u∈[k,2s+1] remain possible on that exact fibre. This is an integral interpolation statement, not a construction of a global shtuka.

## Exact check

```js
const val=x=>{if(x===0n)return Infinity;let j=0;while(x%2n===0n){x/=2n;j++;}return j;};
for(let s=2;s<=256;s++){
 const c=1n<<BigInt(s),R=[];
 for(let j=0;j<s;j++){
  const t=(1n<<BigInt(j))-1n,b=2n*c,d=(3n+4n*t)*c,x=b*d,y=(c-b)*(c-d),z=c-b-d;
  const marks=[val(c),val(d-b),val(b),val(d),val(b-c),val(d-c)];
  if(String(marks)!==String([s,s,s+1,s,s,s+1]))throw Error('marks');
  const u=Math.min(val(x),val(y),val(z)),v=val(x*y)-u;
  if(u!==s+2+j||u+v!==4*s+2||d%(4n*c)!==3n*c)throw Error('Smith');
  R.push(d);
 }
 if(val(R.at(-1)-R.at(-2))!==2*s)throw Error('precision');
}
```

## Odd-prime extension: all six valuations can be equal

For p≥5 put c=p^s, A=(0,c), B=(2c,(-1+pt)c), t≥0. All six labelled edges now have exactly valuation s, since modulo p the normalized labels 0,1,2,−1 are distinct. Every chart agrees modulo p^(s+1). Both triangular diagonal entries have valuation 2s, while the linear remainder is −ptc. The Smith pair is therefore
`(u,4s−u)`, where `u=min(2s,s+1+v_p(t))`.
For s≥2 this realizes all pairs from (s+1,3s−1) to (2s,2s), at the same complete edge-valuation array and index. For address precision N≥s+1, the worst possible hidden spread in the largest exponent is exactly max(0,2s−N): a nonzero linear coefficient modulo p^N fixes u, and a zero one admits every value u from N through 2s when N≤2s. For p=3 the same result holds with t≠1 mod 3. The only internal edge whose valuation changes is the one within B, now s+1; the two cosets needed to attain the extremal spread at N=s+1 are t=0 and t=2 modulo 3, both allowed. For N>s+1 the extremal choices can stay in t=0 modulo 3.

Thus the missing precision is not specifically dyadic or an artefact of having two edge lengths: at p≥5 the marked valuation board can be entirely monochromatic. The general degree-two observation behind both cases is that known cross valuations determine both diagonal valuations, so the only hidden Smith information is the linear coefficient truncated at the smaller diagonal valuation.
