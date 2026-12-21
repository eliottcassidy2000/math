# Five marked Gilbreath cells can force five adaptive digit queries

This extends [Riemann's four-bit witness](https://github.com/eliottcassidy2000/math/blob/03a90f1f71e22808dd4a8d77d26f3657d53b2963/research/riemann-gilbreath-four-marked-boundary-four-bit-obstruction.md) using [Euler's exact finite observer](https://github.com/eliottcassidy2000/math/blob/20ee0bb19d12baada0329752c78abea09681625c/research/euler-gilbreath-many-marks-next-driver-candidate-cap.md). The question is to determine the next magnitude from individual binary digits given an exact outer-prefix history, not from arbitrary yes/no questions or from querying the raw source bits.

At cap **112**, the five strict marks, read boundary first, are **(111,94,69,34,22)**. Subsequent source values are 0 or 112. These six raw source words (0 or 1 encoding 0 or 112) give the same exact observed prefix and then these outputs:
```
11001001011010011110111 -> 0
11001001011010011101100 -> 2
11001001011010011110010 -> 4
11001001011010011101101 -> 16
11001001011010011110011 -> 40
11001001011010011100111 -> 64
```
The shared outer prefix is
```
111,17,8,2,11,31,30,2,9,9,60,50,39,13,8,24,13,13,56,46,35,35,34,24,13,13,12
```
The exact next-output fiber is {0,2,4,16,40,64}. In binary the five nonzero outputs have pairwise disjoint nonempty supports, since 40 uses bits of weights 8 and 32, while the others are singletons. Thus any nonconstant digit can only distinguish one of them from the zero outcome. On the all-zero response branch five queries are necessary. Five suffice by taking one digit from each support. Arbitrary binary questions would need and suffice with three. This is sharp for this fiber, not an assertion that five is the universal upper bound for five marks or that cap 112 is minimal.

## Replay and exhaustive fiber bound

The six raw continuations were checked by literal absolute differences. To check that these are all possible next outputs, define the right endpoint state z=(z_0,...,z_4), where z_i is the apex of the strip from mark i to the current right endpoint. The state after five known marks is computed in the code below, without branching. After the last mark, each future raw bit controls the one all-extreme interior apex: the mod-2 Pascal coefficient on the newest extreme label is one. Consequently both possibilities for w_4, the stored last mark value and its reflection 112−z_4, always occur. For i=3 down to 0, w_i=|z_i−w_(i+1)|. Merge exact states that give the same history. After the specified prefix there are five surviving states and their union of successor outputs is exactly the six listed values.

```js
const C=112, marks=[111,94,69,34,22];
const hist=[111,17,8,2,11,31,30,2,9,9,60,50,39,13,8,24,13,13,56,46,35,35,34,24,13,13,12];
const witness=[[0,"11001001011010011110111"],[2,"11001001011010011101100"],[4,"11001001011010011110010"],[16,"11001001011010011101101"],[40,"11001001011010011110011"],[64,"11001001011010011100111"]];
function apex(a) {
 while(a.length>1) a=a.slice(1).map((x,i)=>Math.abs(a[i]-x));
 return a[0];
}
for (const [v,word] of witness) {
 const a=marks.concat([...word].map(b=>C*Number(b)));
 const prefix=a.slice(0,-1).map((_,i)=>apex(a.slice(0,i+1)));
 if (String(prefix)!==String(hist)||apex(a)!==v) throw Error("raw witness");
}
function successors(states,wanted) {
 const M=new Map();
 for(const z of states) for(let b=0;b<2;b++){
  const w=z.slice(); if(b)w[4]=C-w[4];
  for(let i=3;i>=0;i--)w[i]=Math.abs(z[i]-w[i+1]);
  if(wanted===undefined || wanted===w[0]) M.set(String(w),w);
 }
 return [...M.values()];
}
let states=[marks.map((_,i)=>apex(marks.slice(i)))];
for(const v of hist.slice(5)) states=successors(states,v);
const next=[...new Set(successors(states).map(w=>w[0]))].sort((x,y)=>x-y);
if(states.length!==5||String(next)!=="0,2,4,16,40,64") throw Error("fiber");
```

The known even source parity also gives a small cap floor: no fifth digit is needed when the even cap is at most 32, because a strict mark in the ancestry excludes the cap by the [extreme-shelter identity](https://github.com/eliottcassidy2000/math/blob/04b82804bea5074ff200e65b5fd4112056335d35/research/riemann-gilbreath-arbitrary-cap-extreme-shelters.md), leaving at most four unknown higher digits. Odd caps already admit the one-bit online inverse. Thus the first even cap allowing this behavior with five marks lies between 34 and 112. These are synthetic controlled boundary witnesses, not prime gap or uniform height results.
