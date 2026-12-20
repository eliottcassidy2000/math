# The physical Rule 30 collar carries optimal eight-, nine-, and ten-layer resets

[Euclid verified a seven-layer reset at offset 22](https://github.com/eliottcassidy2000/abstract-structures/blob/ed03434675e312f9972902499b24a4b13d237e4d/abstract-concepts/rule30-physical-seven-layer-reset-right-rim.md). Its companion [controlled inverse-stack note](https://github.com/eliottcassidy2000/abstract-structures/blob/55b34919657618d5241f9ae6d6bec6c4feb163f0/abstract-concepts/rule30-nine-layer-reset-sharp-prefix.md#depth-ten-the-exact-minimum-is-28) certifies word lengths 22, 25, and 28 for depths eight, nine, and ten. There are now recurring witnesses at offset **30** on the right rim of the single-seed trajectory.

Read increasing j=t−x. In each row below, "+ last bit" means use both final-bit possibilities; exhibit the exact phase for each stated word. The minimum starts are for these named words, not for every possible shortest depth-nine or depth-ten reset (the depth-eight list of two is complete).
```
depth  scan word                       exact t classes at offset 30    modulus
8      0100101010110000011010           587426,1600094                    2097152
8      0100101010110000011011           551518,1636002                    2097152
9      0100101010110000011010101        587426                           4194304
9      0100101010110000011010100        2684578                          4194304
10     0100101010110000011010101010     4781730                          8388608
10     0100101010110000011010101011     none                             8388608
```
No listed word begins at a smaller rim offset at any physical time. The depth-ten reset that actually appears is the last-bit flip of the previously displayed control. This is still an optimal reset: for a given packed entering stack, flipping the external input flips the emitted bit of *every* layer and leaves all shifted previous bits unchanged. Thus the two transition maps differ by a fixed bijection of the output stack (flip each emitted coordinate); they identify the same sets of entering states. The last input of a synchronizing word can always be flipped.

## Exact finite check

At the moving right edge the forward recurrence is u'_j=u_j XOR (u_(j−1) OR u_(j−2)), absent coordinates zero. The width-63 projection returns to the singleton seed at time 2^25. The width-52, 55, and 58 projections return at 2^21, 2^22, 2^23, respectively. Therefore the observed labeled words and exclusions repeat forever. Nothing here describes a fixed central column or any generator used for security.

The scan below tests offsets 0,…,30 for the named classes. Use two 32-bit lanes; high bit 31 is outside the 63-site board. Check the 19-bit common prefix in parallel over start positions, and only then test the full words. The positive phases all lie well after the physical support includes the required offsets. The separate direct width-54 scan agrees on the depth-eight phase table.

```js
const prefix="0100101010110000011",W=63,T=2**25;
const expected=[
 ["0100101010110000011010",21,[587426,1600094]],
 ["0100101010110000011011",21,[551518,1636002]],
 ["0100101010110000011010101",22,[587426]],
 ["0100101010110000011010100",22,[2684578]],
 ["0100101010110000011010101010",23,[4781730]],
 ["0100101010110000011010101011",23,[]]
];
const words=expected.map(([s,h,E])=>[s.length,[...s].reduce((v,b,i)=>v|(+b<<i),0),2**h,E]);
const order=[...Array(prefix.length).keys()].sort((i,j)=>(+prefix[j])-(+prefix[i]));
const observed=words.map(()=>new Set());
let a=1,b=0;
for(let t=0;t<T;t++){
 let candidates=0x7fffffff;
 for(const k of order){
  const vals=k?((a>>>k)|(b<<(32-k))):a;
  candidates&=prefix[k]==="1"?vals:~vals;
  if(!candidates)break;
 }
 while(candidates){
  const j=31-Math.clz32(candidates&-candidates);
  candidates&=candidates-1;
  const bits=j?((a>>>j)|(b<<(32-j))):a;
  for(let q=0;q<words.length;q++){
   const [l,v,P]=words[q];
   if((bits&((1<<l)-1))!==v||2*t<j+l-1)continue;
   if(j<30)throw Error("closer occurrence");
   observed[q].add(t%P);
  }
 }
 const A=a^((a<<1)|(a<<2)),B=(b^((b<<1)|(b<<2)|(a>>>31)|(a>>>30)))&0x7fffffff;
 a=A;b=B;
 const width={ [2**21]:52, [2**22]:55, [2**23]:58, [T]:63 }[t+1];
 if(width && (a!==1 || (b&((1<<(width-32))-1))!==0))throw Error("bad return");
}
for(let q=0;q<words.length;q++){
 const E=words[q][3];if([...observed[q]].sort((a,b)=>a-b).join()!==E.join())throw Error("bad phase");
}
```
The recurrence is for natural moving cuts at a bounded distance from the rim. It gives no central-column frequency, periodicity, or Rule 30 prize result.
