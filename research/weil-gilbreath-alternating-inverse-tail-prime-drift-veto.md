# The eight displayed deep inverse tails all fail at 17

The [depth-250 two-flip audit](https://github.com/eliottcassidy2000/math/blob/b58a59b3f6d9e6b2ec8fc3a113a7ea06d539d9b8/research/gilbreath-two-lower-flips-depth-250-single-prime-veto.md) sees the same prime 17 eliminate all surviving paths in its finite range. The [eight explicit infinite alternating-tail constructions on the wheel through 13](https://github.com/eliottcassidy2000/math/blob/6647c084a344ad35136a033f70a356b87de41e22/research/gilbreath-two-lower-signs-eight-infinite-13-wheel-phases.md) all fail at 17 at **every** depth in their proved range. This does not cover alternative top words or prove a cutoff for the whole two-flip family.

Once the marked flips have ended, let the current height be H, the fixed row-one excess C, the next dyadic increment D, and the first tail sign s∈{−1,1}. At even and odd positions in the alternating tail, respectively,

    h_(2l)=H+(2sD/3)(1−4^(-l)),
    h_(2l+1)=H+2sD/3+sC+(sD/3)4^(-l).

These are the sums of the signed pairs, and are valid over any residue field of characteristic p>=5. Put T=2 ord_p(4)=lcm(2,ord_p(2)). The cyclic geometric sums vanish, so each length-T block returns to the same marked height/excess/exponent phase while translating the named output label by

    −T [2H+(4sD)/3+sC].

If this drift is nonzero mod p, observing a given place in p such blocks fills all residues; two such batches hit each residue at least twice. Thus a potentially prime alternating tail of that length must have p divide 6H+4sD+3sC. This condition measures the actual label drift, not merely repetition of the height phase.

At p=17, ord(2)=8. Every one of the eight marked prefixes has nonzero drift on both lifts of its depth class from mod 60 to mod 120. In fact the exact replay shows that by move **67** all classes have covered every residue, and by move **95** each residue has occurred at least twice. Their positive odd labels are strictly increasing in forward order, so even an exceptional occurrence of the prime 17 itself cannot rescue an all-prime translation: two distinct labels are multiples of 17.

The [CRT columns](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/repunit-crt-columns/archive-notes.md) keep the exponent period separate from transport, the [local update card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) retains the integer label register, and the [prime admissibility card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-gap-admissibility/archive-notes.md) is why the twice-covered residue gives a stronger unconditional veto. The finite depth-72 positive witness is not one of these deep alternating constructions.

## Exact mod-17 replay of the published eight marked prefixes

```js
const W=[[4,9718,"+-+-+++-+----+--+-+-++",1,[2,3]],[5,9752,"-+-+-+++-+----+--+-+-++",1,[3,4]],[28,14023,"+-+-+++-+----+-+++-++--+---+-+-+--",-1,[2,3]],[29,8597,"-+-+-+++-+----+-+++-++--+---+-+-+--",-1,[3,4]],[41,13081,"++--++-+--+--++-++",1,[6,7]],[42,6322,"-++--++-+--+--++-++",1,[7,8]],[50,7684,"-+-+-++--++-++++++-+---+-++++-++--+--",-1,[1,2]],[51,14519,"--+-+-++--++-++++++-+---+-++++-++--+--",-1,[2,3]]];
const mod=(a,p)=>(a%p+p)%p, rows=[];
for(const [phase,,prefix,s0,flips] of W)for(const shift of [0,60]){
 const d=phase+shift,L=prefix.length,C=new Uint16Array(17);
 let x=0,h=mod(2**(d%8)+1,17),c=0,first=0,twice=0,drift;
 C[0]++;C[mod(2*h,17)]++;
 for(let j=1;j<=L+272;j++){
  const D=2**mod(d-j,8);
  const s=j<=L?(prefix[j-1]==="+"?1:-1):s0*(-1)**(j-L-1);
  h=mod(h+s*(D+c),17);x=mod(x-2*h,17);C[x]++;
  if(flips.includes(j))c=mod(c+D,17);
  if(j===L)drift=x;
  if(j===L+8)drift=mod(x-drift,17);
  if(!first&&C.every(n=>n>0))first=j;
  if(!twice&&C.every(n=>n>=2))twice=j;
 }
 rows.push([d,drift,first,twice]);
}
if(JSON.stringify(rows)!=="[[4,4,61,94],[64,15,66,67],[5,4,62,95],[65,15,67,68],[28,13,54,85],[88,6,66,90],[29,13,55,86],[89,6,67,91],[41,12,62,75],[101,7,44,76],[42,12,63,76],[102,7,45,77],[50,1,34,69],[110,1,49,61],[51,1,35,70],[111,1,50,62]]")throw Error("audit");
```
