# Stable Rule 126 crossing counts: the first doubling costs two, the rest cost three

Continue the [cross-reset count at exact lag](https://github.com/eliottcassidy2000/math/blob/086dbc7bac32b09943665342e642a7c8f45ca3b3/research/rule126-cross-reset-triples-exact-lag-counts.md). Write C(h) for the stable count once the final dyadic block has length at least 2h. Then
```
C(2h) = 2 C(h), h odd;
C(2h) = 3 C(h), h even.
```
Thus for odd g and j≥1, C(2^j g)=2·3^(j−1) C(g). There is also an exact 24-state binary-carry count of C(g), requiring O(log g) arithmetic operations rather than enumerating addresses.

## Stable three-part carry coordinates

For each ε∈{0,1} set A=floor((h+ε)/2), B=h−1−A. Starting from the cited three-mask criterion, put a=h−1−u and c=B−a−s. The range bound becomes a,s,c≥0 and a+s+c=B. In a stable block, the third mask is equivalent to a being a submask of B−s, by complementing the low bits of the earlier-block comparison operand. Thus the three tests, in an order adapted to the two seams, are
```
a & c = 0,    s & (A+c) = 0,    (s+A) & (h+c) = 0.
```
For the first test use B−s=a+c. For the others, substitute u=A+s+c and u+h=A+s+c+h into the two submask tests. The equivalence b is a submask of b+d iff b&d=0 then gives the disjoint masks. Write F(A,B,h) for the count of these tuples (zero if B<0); summing it over the two ε gives C(h).

## The first low bit proves the doubling law

At lag 2g both ε terms are F(g,g−1,2g). When g is even, its low bits A,B,h are 0,1,0. The three low unknown bits must have odd sum and the masks exclude the all-one choice. Exactly one is 1, yielding three choices with zero carries. Removing the low bit divides the lag and both other parameters by two with flooring, proving the factor three.

When g=2j+1, the low parameter bits are 1,0,0. The only allowed low triples (a,s,c) are (0,0,0) and (0,1,1). The zero choice leaves (A',B',h')=(j,j,g). The nonzero choice leaves (j+1,j−1,g): the a+s+c sum carries one, while A+c and A+s each carry one. Those are exactly the two ε terms at lag g. This proves the factor two. B'<0 contributes no tuple, including the boundary g=1.

## The carry reader

Track the carries of a+s+c, A+c, A+s and h+c. The first is in {0,1,2}; each other carry is in {0,1}; there are at most 24 states. At a bit choose the three new bits, require the output of the first sum to equal the corresponding bit of B, and enforce the three disjointness conditions. At the end all high bits of a,s,c are forced zero. The other sums can have a final one-bit carry; the last disjointness check must still be applied. This is a constant number of transitions per digit. The replay compares against the explicit three-mask counters through lag 2048.

```js

function F(A,B,h){
 if(B<0)return 0n;
 let T=new Map([[0,1n]]);
 for(;A||B||h;A=Math.floor(A/2),B=Math.floor(B/2),h=Math.floor(h/2)){
  const U=new Map();
  for(const [i,w] of T)for(let a=0;a<2;a++)for(let s=0;s<2;s++)for(let c=0;c<2;c++){
   let x=a+s+c+(i>>3),y=(A%2)+c+((i>>2)&1),z=(A%2)+s+((i>>1)&1),v=(h%2)+c+(i&1);
   if(x%2!==B%2 || (a&c) || (s&(y%2)) || ((z%2)&(v%2)))continue;
   let j=(x>>1)*8+(y>>1)*4+(z>>1)*2+(v>>1);
   U.set(j,(U.get(j)??0n)+w);
  }
  T=U;
 }
 // At this point no higher bits of a,s,c are permitted by their prescribed sum B.
 // The three auxiliary sums may still have a carry; enforce the mask also on that bit.
 let result=0n;for(const [i,w] of T)if((i>>3)===0&&!(((i>>1)&1)&(i&1)))result+=w;
 return result;
}
function C(h){let ans=0n;for(let e=0;e<2;e++){let A=Math.floor((h+e)/2);ans+=F(A,h-1-A,h);}return ans}
function check(h){
 let L=2;while(L<2*h)L*=2;let total=0;
 for(let u=Math.ceil((h-1)/2);u<=Math.min(h-1,L-1-h);u++)
  for(let e=0;e<2;e++)
   for(let s=0;2*s+e<=2*u+1-h;s++)
    if (!(s&~u) && !((s+((h+e)>>1))&~(u+h)) && !((h-1-u)&(s+((L-h+e)>>1))))total++;
 return BigInt(total);
}
let replay=0;
for(let h=1;h<=2048;h++){const r=C(h);if(r!==check(h)||C(2*h)!==(h%2?2n:3n)*r)throw Error([h,String(r)]);replay++}

console.log({replay,example:String(C(2**30-1))});
```

This separates exact lag dependence from the [whole-block total recurrence](https://github.com/eliottcassidy2000/abstract-structures/blob/a3514941ba2c74f32781e085cd3f3090224e46bc/abstract-concepts/rule126-cross-reset-triples-total-recurrence.md) and the [column-resolved central count](https://github.com/eliottcassidy2000/abstract-structures/blob/3d97ecfc4434b551e60cce30ed9ef11282c1b393/abstract-concepts/rule126-cross-reset-lag-stabilization-and-stern-center.md). It concerns only the public Rule 126 single-seed orbit, not the Rule 30 prize.
