# One moment suffices for a four-distinct-slot radix 35777/9

The usual sparse-gap ladder [fixes two moments](https://github.com/eliottcassidy2000/math/blob/4ac63e1366dd3526f4c17a338cfac0621a22aeb8/research/pollock-sparse-digit-gap-ladder.md) so later translating a scaled block does not change its relative outputs. If one is willing to avoid conflicts by choosing the scale rather than translating each block, **only the index sum is needed**. With indices bounded by 120, four distinct positive slots in one sum-only fiber already give an effective radix of 35777/9. This is a finite bank, not incompatible with larger or unbounded radices from growing angular banks.

## Finite bank

With F(x)=(x³−x)/6, use 1≤x₁<x₂<x₃<x₄≤120 and Σx_i=219. The sorted distinct outputs between 142546 and 321386 have both endpoints, 28,772 entries and maximum gap 45. Their width 178840 gives 1+178840/45=35777/9. A separate five-distinct-slot bank with maximum index 65 and total 165 has 23,179 values from 37025 to 70517 with maximum gap six, radix 5583. These certificates do not assert optimality outside the stated finite compilations.

```js
function check(k,B,S,lo,hi,g,n){
 const V=new Set(), F=x=>(x*x*x-x)/6;
 function go(a,rem,s,t){
  if(!rem){if(!s&&lo<=t&&t<=hi)V.add(t);return;}
  for(let x=a;x<=B-rem+1&&rem*x+rem*(rem-1)/2<=s;x++)
   go(x+1,rem-1,s-x,t+F(x));
 }
 go(1,k,S,0);
 const a=[...V].sort((x,y)=>x-y);
 if(a[0]!==lo||a.at(-1)!==hi||a.length!==n||
   Math.max(...a.slice(1).map((v,i)=>v-a[i]))!==g)throw Error("bank");
}
check(4,120,219,142546,321386,45,28772);
check(5,65,165,37025,70517,6,23179);
```

## Distinctness without block translation

Multiplying the indices by d sends each output relative to another output at the same sum to d³ times the old difference: F(dx)=d³F(x)+(d³−d)x/6. Suppose the accumulated interval has length L and the new fixed bank has gap g and width W. Choose positive scale d≤(L/g)^(1/3); the interval grows by Wd³.

If the base bank uses indices in [1,B], a collision with an earlier block at scale e forces d/e=b/a for some base indices a,b in [1,B]. Each earlier block excludes at most B² choices, and matters only if e≥d/B. To see that one can skip just a constant number of scales, let X=(L/g)^(1/3) and require d≥X/2. This yields interval growth at least 1+W/(8g), so X grows by at least ρ=(1+W/(8g))^(1/3)>1. Any conflicting earlier block then had X_earlier≥X/(2B), giving at most 1+ceil(log(2B)/log ρ) relevant earlier blocks. Take the initial interval large enough (a constant depending on the bank) that the largest permitted nonforbidden scale is X−O(1) and ≥X/2. The relative losses O(1/X) are summable, so the resulting lengths are comparable to (1+W/g)^j after j steps.

There is no need to count conflicts with the seed. Use a seed whose own choices have fixed sum and square sum, such as a fixed finite stage of the older distinct ladder, and after constructing all later blocks translate the seed above every index of every later block. Its relative outputs do not change, by the two fixed moments. Its translated indices contribute only O(M^(1/3)) to the total because the seed has constant size. The later scales form a geometric sequence, so their combined index sum is O(M^(1/3)) as well. The four-slot bank gives 4 log_(35777/9) M+O(1) distinct terms for a constructed interval of length M, all in one common first-moment fiber. The square moments need not agree.

The exact transfer ΣO=4ΣF+Σx and Σcubes=6ΣF+Σx still applies, with the known finite residue selector appended if a consecutive rather than stepped interval is wanted. In contrast, dropping the square moment generally loses the analogous icosahedral/dodecahedral transfer. This is growing-slot interval coverage, not a five-term or seven-term proof.
