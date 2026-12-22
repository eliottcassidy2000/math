# Rule 30: the 254 and 1022 fibers occur, at sharp minimum widths 29 and 33

This resolves the explicit depth-four open case in [Euclid's near-maximal hole and full-fiber width paper](https://github.com/eliottcassidy2000/math/blob/b0be1b4439602c04375b7dded9180a52de70463c/research/euclid-rule30-wall-full-fiber-width-and-universal-near-maximal-hole.md), and extends it one depth. In precisely its fixed-width left-wall model and right-to-left scan order, the following words have the indicated numbers of actual iterated prehistories:

| depth k | target | first width | word |
|---|---:|---:|---|
|4|254|29|10000010010001000010100010011|
|5|1022|33|100011111101101100010101101111011|

Every 0,...,253 and 256 was already found at depth four by Euclid; together with his universal missing-one theorem, the depth-four cardinality spectrum is now **exactly {0,...,254,256}**. At depth five we certify only the near-full value, not every lower value.

## Monotone-defect selector proof

The initialized multiplicity vector has 4^k units of mass and evolves by deterministic state maps. Its positive masses can merge but never split. To end with zero-wall mass 4^k−2 requires a complementary mass of exactly two. Every prefix of such a word therefore has at least one positive group of size one or two, since the terminal complementary groups are unions of earlier groups. So reject a successor vector whenever its smallest positive mass exceeds two. This is a sound irreversible pruning rule, not a heuristic beam search. Deduplicating identical multiplicity vectors preserves all suffix behavior. Breadth-first exploration on the retained states proves the first successful word has minimum width. The initialized state bank and G transition below use Euclid's staggered boundary initialization. At depth four, the first successful edge occurs after popping state index 882, with 938 retained vectors discovered and 568 rejected successor edges. At depth five the corresponding numbers are 16,086,21,434,7,282. No assertion that these are the full retained-state counts.

More generally for desired deficit D, a necessary condition for a prefix is that some union of its positive mass groups total D. This subset-sum refinement can be maintained as a bounded bitset and propagated without tracking individual guesses. It is a necessary not sufficient selector; identical mass profiles may occupy different stack states. The explicit depth-four/five branch counts are respectively (64,64,62,64) and (256,256,254,256), exactly the recursive "one near-full branch, three full branches" compiler pattern.

## Reproducible shortest-word search
```js
function first(k,D){
 const N=4**k,G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
 let initial=new Uint16Array(N);
 for(let u=0;u<N;u++){
  let pref=[],s=0;
  for(let j=0;j<k;j++){
   let a=u>>(2*j)&3,e=[a&1,a>>1];
   for(let b of pref){a=G(b,a);e.push(a>>1)}
   pref=e;s|=a<<(2*j);
  }
  initial[s]++;
 }
 let T=[new Uint16Array(N),new Uint16Array(N)];
 for(let y=0;y<2;y++)for(let s=0;s<N;s++){
  let b=y,t=0;
  for(let j=0;j<k;j++){let a=G(b,s>>(2*j)&3);t|=a<<(2*j);b=a>>1}
  T[y][s]=t;
 }
 const sparse=v=>{let a=[];for(let s=0;s<N;s++)if(v[s])a.push(s,v[s]);return a};
 const key=a=>String.fromCharCode(...a);
 let S=[sparse(initial)],I=new Set([key(S[0])]),parents=[[-1,-1]],pruned=0;
 for(let head=0;head<S.length;head++){
  let a=S[head];
  for(let y=0;y<2;y++){
   let v=new Uint16Array(N);
   for(let j=0;j<a.length;j+=2)v[T[y][a[j]]]+=a[j+1];
   if(v[0]===N-D){
    let bits=[y],h=head;
    while(parents[h][0]>=0){bits.push(parents[h][1]);h=parents[h][0]}
    return {word:bits.reverse().join(""),head,retained:S.length,pruned};
   }
   if(!v.some(c=>c>0&&c<=D)){pruned++;continue}
   let z=sparse(v),s=key(z);
   if(!I.has(s)){I.add(s);S.push(z);parents.push([head,y])}
  }
 }
 return null;
}
const out4=first(4,2),out5=first(5,2);
if(out4.word!=="10000010010001000010100010011"||out4.head!==882||out4.retained!==938||out4.pruned!==568)throw Error("depth four");
if(out5.word!=="100011111101101100010101101111011"||out5.head!==16086||out5.retained!==21434||out5.pruned!==7282)throw Error("depth five");
```

## Independent inverse and forward replay
For each top word, generate actual predecessors without the stacked automaton. Guess its two leading bits, peel the rule with explicit Boolean recurrence, and check both wall zeros. Repeat k times; then verify every resulting predecessor by forward BigInt iteration.

```js
function pre(s){
 let out=[];
 for(let a=0;a<2;a++)for(let b=0;b<2;b++){
  let x=[a,b];for(let i=0;i<s.length;i++)x.push(Number(s[i])^(x[i]|x[i+1]));
  if(x.at(-2)===0&&x.at(-1)===0)out.push(x.slice(0,s.length).join(""));
 }
 return out;
}
for(let [w,k,expected] of [[out4.word,4,[1,4,16,64,254]],[out5.word,5,[1,4,16,64,256,1022]]]){
 let layer=[w],sizes=[1];
 for(let j=0;j<k;j++){layer=layer.flatMap(pre);sizes.push(layer.length)}
 if(String(sizes)!==String(expected)||new Set(layer).size!==layer.length)throw Error("actual inverse");
 let mask=(1n<<BigInt(w.length))-1n;
 for(let x of layer){let z=BigInt("0b"+x);for(let j=0;j<k;j++)z=((z<<2n)^(z|(z<<1n)))&mask;if(z!==BigInt("0b"+w))throw Error("forward")}
}
```

## Three archive transfers
- [July knot Blanchfield mirror-mixture selector](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/07-reflections/knot-blanchfield-mirror-mixture-selector-opus-20260725.md) detects a two-sided residual invisible to one scalar concordance value. Here the terminal missing mass is a separate complement, not just the main state's growth.
- [June S599 state-local frontier gain](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/07-reflections/state-local-frontier-gain-the-computational-decomposition-s599.md) computes an incremental survival mask. Our exact selector similarly acts on a frontier, but its monotonicity allows lossless rejection rather than a finite beam.
- [August three-face Helly defect](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/07-reflections/three-support-face-helly-defect-and-binary-origin-width-codex-20260803.md) distinguishes pairwise availability from common witnesses across all faces. In the inverse stack one may not independently choose each branch's attainable multiplicity; the single word must carry the joint state.

This is a finite fixed-wall prehistory result, not one of the Rule30 center-column prizes or a claim that every depth admits the deficit-two value. It supplies an exact loss-budget selector for further searches.
