# Cap 14: six quadratic taps versus eight linear taps

For the 58-label cap-14 mode-2 shape census, retain the seven Rule 90 bits in row 44 starting at offset 3 (zero based). The shape comes from the finite wheel model of the [pinned enumerator](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js). Tap `3i+b` is bit b of half-gap i. The receiver knows which one of the selected taps is erased; exactly one checksum bit is retained. Its rule can depend on the erased index, but not on the content of the trusted block.

[Heraclitus](https://github.com/eliottcassidy2000/math/blob/f8f11a8a0a881a9be6399adcaabb5c44816fc4f1/research/heraclitus_gilbreath_cap14_mixed_bit_single_erasure_20261214.md) proved six taps are optimal for unrestricted Boolean checksums. **Degree two attains six. Requiring affine checksums increases the exact optimum to eight.** The affine threshold and one fallback quartet were also obtained independently in this [parallel certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/c5d1437a59f9510b38494c389069ca6b9bf5cd05/abstract-concepts/gilbreath-mixed-bit-erasure-linear-checksum-eight-taps.md); the explicit quadratics and common zero-fill obstruction are separate checks.

## Six taps, quadratic

In the following display, the name of a tap denotes its bit, multiplication is AND, and addition is XOR. The tap set is (3,4,78,90,165,166). A rule never uses its erased input.

| Erased | Checksum |
|---|---|
| 3 or 166 | x90 + x78·x90 + x165 + x4·x165 |
| 4 | x3 + x3·x78 + x78·x90 + x166 |
| 78 | x90 + x4·x90 + x165 + x4·x165 + x90·x166 |
| 90 | x3 + x4 + x3·x4 + x78 + x4·x78 + x166 + x78·x166 |
| 165 | x3 + x4 + x3·x4 + x78 + x78·x90 + x166 |

At these six taps, **each** of the six erased-index problems separately needs degree two. Moreover, replacing “known erasure” by “always substitute zero and use the same Boolean function” fails on this tap set at every degree. Encode bit j of an integer by the j-th listed tap. The union over erasures of the projected conflict graphs after zero-filling contains the triangle (57,19,51): all three edges require opposite outputs. This does not rule out schemes that preserve an explicit erasure symbol or use other tap sets.

## Eight taps, two independent fallback rules

Take the two disjoint parity checks on tap sets {1,3,68,165} and {4,51,80,166}. Each alone distinguishes every collided pair. After one erased tap at least one check remains intact. Thus it suffices to store a one-bit result computed using the known erasure, not to store both check values.

For the lower bound, there are 20 doubleton fibers and no larger fibers. Form a 20-row difference matrix C with one column per raw tap. A check on surviving taps solves Cc = 1. The constant term of any affine rule cancels. As two rows have entire support {3,4} and {165,166}, these four taps must be present. Test the compulsory four plus each triple from the other 167 taps. No triple works, so monotonicity rules out every smaller set as well. There are exactly 762,355 triples. The independent certificate below does only this lower-bound scan and checks both witnesses.

A single common set of affine coefficients restricted to the surviving taps is impossible even with all taps: on the row with support {3,4}, erasing 3 and then 4 forces both coefficients to be 1, but erasing 165 leaves both and yields 0. This is a restriction on the observer, not on the Rule 90 dynamics.

## Archive-derived test

[Exact versus noisy trace](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces) says to place error correction at the actual observation layer: a dropped bit, a dropped gap, and zero substitution are different. [Matrix halves](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-binary-matrix-halves) suggests preserving the collision row and the tap column rather than identifying the difference matrix with a tournament. [Missed interaction](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) suggests adding pair products first, before increasing raw tap count. Here those mixed columns make up precisely the loss incurred by requiring linear rules at the six-tap optimum. This is a finite wheel-model shape result, not an integer wall bound, prime statement, or Chan–Pak result.

## Replay

Copy the pinned enumerator through the closing brace of `shapes()`, then append the following. Rows, taps and erasures are reconstructed from the wheel enumerator.

```js
const G=shapes()[58].map(w=>w.slice(1).map((v,i)=>(v-w[i])/2));
const X=G.map(g=>g.flatMap(x=>[x&1,x>>1&1,x>>2&1]));
const F=new Map();G.forEach((g,i)=>{let r=g.map(x=>x&1);for(let t=0;t<44;t++)r=r.slice(1).map((v,p)=>v^r[p]);const k=r.slice(3,10).join('');if(!F.has(k))F.set(k,[]);F.get(k).push(i);});
if([...F.values()].some(a=>a.length>2))throw Error("fiber");
const E=[...F.values()].filter(a=>a.length===2), H=(1<<E.length)-1, L=X[0].length;
const C=Array.from({length:L},(_,p)=>E.reduce((s,[a,b],i)=>s|((X[a][p]^X[b][p])<<i),0));
function solve(cs, target=H) {
 const piv=Array(20).fill(0), w=Array(20).fill(0n);
 for(let j=0;j<cs.length;j++){let v=cs[j],m=1n<<BigInt(j);while(v){const i=31-Math.clz32(v);if(!piv[i]){piv[i]=v;w[i]=m;break;}v^=piv[i];m^=w[i];}}
 let m=0n;while(target){const i=31-Math.clz32(target);if(!piv[i])return null;target^=piv[i];m^=w[i];}return m;
}
const base=[3,4,165,166], rest=Array.from({length:L},(_,i)=>i).filter(i=>!base.includes(i));
const Z=T=>E.map(([a,b])=>[a,b].map(i=>T.reduce((s,p,j)=>s|(X[i][p]<<j),0)));

const ok=(b)=>{if(!b)throw Error("certificate failed");};
ok(E.length===20);
const support=i=>C.flatMap((x,p)=>((x>>>i)&1)?[p]:[]).join();
ok(E.some((_,i)=>support(i)==="3,4"));
ok(E.some((_,i)=>support(i)==="165,166"));
const good=(T,e)=>solve(T.filter(p=>p!==e).map(p=>C[p]))!==null;
for(const T of [[1,3,68,165],[4,51,80,166]])ok(good(T,-1));
let count=0;
for(let i=0;i<rest.length;i++)for(let j=i+1;j<rest.length;j++)
for(let k=j+1;k<rest.length;k++){
  const T=base.concat(rest[i],rest[j],rest[k]);
  ok(!T.every(e=>good(T,e)));count++;
}
ok(count===762355);
const T=[3,4,78,90,165,166], z=Z(T);
const checks=[
 [[90],[78,90],[165],[4,165]],
 [[3],[3,78],[78,90],[166]],
 [[90],[4,90],[165],[4,165],[90,166]],
 [[3],[4],[3,4],[78],[4,78],[166],[78,166]],
 [[3],[4],[3,4],[78],[78,90],[166]],
 [[90],[78,90],[165],[4,165]],
];
for(let e=0;e<T.length;e++){
  ok(!good(T,T[e]));
  ok(checks[e].every(a=>!a.includes(T[e])));
  const v=checks[e].map(a=>a.reduce((s,p)=>s|(1<<T.indexOf(p)),0));
  const f=x=>v.reduce((s,m)=>s^Number((m&x)===m),0);
  ok(z.every(([a,b])=>(f(a)^f(b))===1));
}
const Q=z.flatMap(row=>T.map((_,e)=>row.map(x=>x&~(1<<e))));
ok([[57,19],[19,51],[51,57]].every(([a,b])=>
  Q.some(([u,v])=>(u===a&&v===b)||(u===b&&v===a))));
console.log("six quadratic taps; eight affine taps; zero-fill triangle");
```

## Addendum: hiding the index at six taps costs exactly one degree

[Fermat's polarized repair](https://github.com/eliottcassidy2000/math/blob/0320ff383f3eaa2e30e3d3e02ccee2f09aa0f473/research/fermat_gilbreath_cap14_polarized_blind_erasure_20261214.md) shows that defaults 7 and 56 (with the first listed tap as least significant bit) are the only possibilities at six taps when neither side knows the erased index. It supplies a cubic. Neither default permits even a quadratic. Here are small certificates, independent of a black-box rank computation:

| Fill mask | Nine observation pairs |
| --- | --- |
| 7 | (61,3), (63,19), (53,19), (45,19), (1,49), (1,53), (1,17), (49,55), (47,55) |
| 56 | (61,17), (60,19), (1,48), (0,49), (49,55), (49,54), (43,55), (42,55), (16,19) |

Every pair must get opposite checksum bits. For each row of this table, XOR the nine constraints. Each degree-one or degree-two monomial appears an even number of times across the 18 endpoints, so the left side is zero for *every* quadratic. The right side is 1. The constant term cancels too. Thus the exact degree at the six-tap minimum moves from two with a marked erasure to three with fixed polarized fills and both sides blind.

Append this verification to the replay above:

```js
const rows=[{"f":7,"obstruction":[[61,3],[63,19],[53,19],[45,19],[1,49],[1,53],[1,17],[49,55],[47,55]]},{"f":56,"obstruction":[[61,17],[60,19],[1,48],[0,49],[49,55],[49,54],[43,55],[42,55],[16,19]]}];
for(const {f,obstruction:W} of rows){
  const masks=[0,1,2,4,8,16,32];
  const fill=(x,a)=>(x&~a)|(f&a);
  for(const [u,v] of W)ok(z.some(([x,y])=>masks.some(a=>masks.some(b=>
    fill(x,a)===u&&fill(y,b)===v || fill(x,a)===v&&fill(y,b)===u))));
  ok(W.length%2===1);
  for(let s=0;s<64;s++)if(s.toString(2).replace(/0/g,'').length<=2)
    ok(W.reduce((p,[u,v])=>p^Number((s&u)===s)^Number((s&v)===s),0)===0);
}
```
