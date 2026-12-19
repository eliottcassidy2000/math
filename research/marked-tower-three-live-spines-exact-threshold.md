# Three live carry spines first coexist at fourteen half-rungs

In the fixed-tag arity-list carry model, let M=2^(h−1) for h≥2. Three round-h mergers first coexist on **14M leaves**. The minimum inventory is unique: four singleton types, two type-(2) blocks, two type-(3) blocks, and the parked chains for their respective first outputs (4), (2,2), (2,3). The height-two minimum is 28 leaves.

Use the [two-spine criterion](https://github.com/eliottcassidy2000/math/blob/4fa941f5d7f88ae251e4a089aa35acff4d79867f/research/marked-permutation-tower-two-live-spines-exact-threshold.md) and its [independent proof](https://github.com/eliottcassidy2000/abstract-structures/blob/00f3e11389a97a949e12aa94320e3227fd3e03e8/abstract-concepts/one-tag-permutation-tower-leaf-budget-holes.md#two-independent-founders-first-coexistence-at-72h1-leaves): a spine with seed type t and starting multiplicity a has normalized cost a·w(t), and two can coexist exactly when all prescribed types are disjoint.

The options of cost at most seven, written (a,t), are:
```
2: (2,∅)
3: (3,∅)
4: (4,∅), (2,(2))
5: (5,∅)
6: (6,∅), (3,(2)), (2,(3))
7: (7,∅)
```

If a cost-two spine is selected, the other two must each cost at least six by the two-spine analysis. The only compatible cost-six spine is (2,(3)); it cannot be selected twice. If a cost-three spine is selected with no cost-two spine, one other spine must have cost four: otherwise the other two, which cannot cost five, both cost at least six. The only compatible cost-four spine is (2,(2)). Among all options through seven the third spine would conflict: cost five or seven uses the empty seed, and the three cost-six options use the empty seed, reuse the type-(2) seed, or need type (3) repeated when the ternary spine needs it parked.

If neither cost two nor cost three is selected, a total at most fourteen allows either two cost-four spines or two cost-five spines. Cost five is unique so the latter cannot work. The cost-four pair is compatible. It rules out cost five via its empty seed and leaves exactly one compatible cost-six option, (2,(3)). These three signatures are disjoint at every h: their parked chains have cores (4), the all-binary chain, and (3), respectively, and their seed multiplicities do not collide. With equality the three prescribed spines fill the whole budget, so no additional data can vary. It follows that all intersections of three events in the round-h enumerator vanish through 14M−1, and their first third-order contribution is a single inventory.

An exhaustive check through 28 leaves enumerated 104,816 multisets. It tests the exact parallel updates, not the signature criterion.

```js
const B=28, types=Array.from({length:B+1},()=>[]);types[1]=[""];
for(let n=2;n<=B;n++)for(let a=2;a<=n;a++)if(n%a===0)for(const t of types[n/a])types[n].push(a+":"+t);
const weights=types.flatMap((ts,n)=>ts.map(t=>[n,t]));
function rounds(xs){const R=[];for(;;){const C=new Map;for(const s of xs)C.set(s,(C.get(s)||0)+1);
 if(C.size===xs.length)return R;
 R.push(xs.length-C.size===0?0:[...C.values()].filter(c=>c>1).length);
 xs=Array.from(C,([s,c])=>c>1?c+":"+s:s);
}}
let checks=0;const first={}, census={};
function enumerate(left,i,xs,n){if(!left){const R=rounds(xs);checks++;
 for(let h=2;h<=R.length;h++)if(R[h-1]>2){
 if(n<14*2**(h-1))throw Error([n,h,xs]);
 if(first[h]===undefined)first[h]=[n,xs.slice()];
 if(n===14*2**(h-1))census[h]=(census[h]||0)+1;
 }return;}
 for(let j=i;j<weights.length&&weights[j][0]<=left;j++){const [w,t]=weights[j];xs.push(t);enumerate(left-w,j,xs,n);xs.pop();}}
for(let n=1;n<=B;n++)enumerate(n,0,[],n);
if(census[2]!==1)throw Error("witness");
console.log({checks,first,census});
```
