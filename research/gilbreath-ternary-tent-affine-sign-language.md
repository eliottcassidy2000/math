# The ternary tent's sign words form one affine binary code

The [local path count](https://github.com/eliottcassidy2000/math/blob/c99f0510abc8f0cfd0d9e66067b26258dd39cac4/research/gilbreath-tent-local-path-entropy-and-exact-unit-counts.md) is not merely a power of two. For the normalized scale classes 5 and 10 modulo 15, the complete sign language at every q≥1 is an affine subspace of the 2q-bit cube, of dimension floor(2q/3). Each sign at a multiple-of-three increment is independently free. When q≡2 mod 3 there is exactly one additional bit; it changes a linked set of nonzero-increment signs together. This dictionary specifies exactly what a further wheel must test jointly.

It suffices to work mod 3, with normalized scale 1: scale 2 complements the sign coordinates. The normalized translation is zero by the leading equal gaps and the inactive 5-wheel. For a state (height h, current label t), code it by 3h+t with t=1,2. A step a with sign ε changes h to h+εa and t to t+2(h+εa), all mod 3, and a zero label kills the transition. The initial state is 1. After the last nonzero tent increment the final zero increment is allowed exactly from states 1,2,5,7.

Write * for an independently free sign at a step divisible by three. Direct propagation of the six-state transition gives the following complete small table (strings are in time order):
```
q=1  -+
q=2  ---- | -+-+
q=3  --**--
q=4  --*+-*++
q=5  --*+-+-*++ | --*++++*--
q=6  --*++**++*--
```
For q larger, the exact successor operation is q→q+6. Prefix every word by `--*++*`, which is the only surviving six-step prefix from 1, returning to 1. Keep the old word unchanged. Append `*++*--` when the old final state is 1 or 5, and `*--*++` when it is 2 or 7. The first suffix lands at 1, the second at 2. To see this, the added suffix has increment residues 0,2,1,0,2,1. From states 4 and 8 it has no completion with the final zero step, while each of 1,2,5,7 has precisely the displayed completion apart from its two free zero-increment signs. The two candidate suffixes cannot be freely interchanged. Middle increments keep exactly their residues when q is enlarged by six, so this classifies every admitted word, not just a subset that scales correctly.

Consequently the invariant is a union of either one or two parallel subcubes, with the same free-coordinate directions. Over F₂, a union of two distinct cosets of a subspace is an affine subspace of dimension one higher. There are exactly 2 floor(q/3) free positions and exactly one extra bit when q≡2 mod 3. This proves the dimension and gives an explicit encoder, not merely a count. The two branch sheets in q≡2 mod 3 finish at different states (1 and 2); extending gives different right suffixes, while on the left they share the prefix. The marked XOR interpretation therefore keeps a common sequence of free coordinates and a single correlated difference word. Imposing another prime wheel still requires testing those specific words; no independent-sign or consecutive-prime assertion follows.

## Exact small-state replay
```js
const mod=x=>(x%3+3)%3, terminal=new Set([1,2,5,7]);
const step=(k,a,s)=>{
  const h=mod((k/3|0)+s*a), t=mod(k%3+2*h);
  return t?3*h+t:0;
};
function walk(init,inc){
 let a=[[init,""]];
 for(const x of inc)a=a.flatMap(([k,w])=>(x%3?[-1,1]:[1]).flatMap(s=>{
  const p=step(k,x,s);return p?[[p,w+(x%3?(s>0?"+":"-"):"*")]]:[];
 }));
 return a;
}
const f=x=>x.map(([k,w])=>k+":"+w).sort().join();
if(f(walk(1,[1,2,0,1,2,0]))!=="1:--*++*")throw Error("prefix");
for(const k of [1,2,4,5,7,8]){
 const actual=f(walk(k,[0,2,1,0,2,1]).filter(([j])=>terminal.has(j)));
 const want=([1,5].includes(k)?"1:*++*--":[2,7].includes(k)?"2:*--*++":"");
 if(actual!==want)throw Error(k);
}
const base=["-+","----|-+-+","--**--","--*+-*++","--*+-+-*++|--*++++*--","--*++**++*--"];
for(let q=1;q<=6;q++){
 const H=Array.from({length:2*q},(_,i)=>i<q?i+1:2*q-i);
 const out=walk(1,H).filter(([k])=>terminal.has(k)).map(([,w])=>w).sort().join("|");
 if(out!==base[q-1].split("|").sort().join("|"))throw Error(q);
}
```
