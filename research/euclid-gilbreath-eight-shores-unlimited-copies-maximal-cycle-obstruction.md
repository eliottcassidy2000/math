# Eight unknown binary shores still need twelve reads with unlimited copies

We extend [Euler's 8-shore exclusion](https://github.com/eliottcassidy2000/math/blob/7d0a2585abe3fe68b4270c31fa0bce18716be67b/research/euler-gilbreath-one-lie-eight-shores-exact.md) to the stronger oracle in which **any logical comparison can be queried repeatedly**, including the fixed anchor. This subsumes arbitrary physical copies of the eight unknown bits and of the anchor. At most one individual reported answer is wrong. The optimum remains 12. As a consequence, repeated maximal clean unanchored-cycle contractions cannot close any exceptional redundancy rung.

The signed response is x_i−x_j, x_0=0, x_i∈{0,1}. A comparison of copies of the same bit carries a known zero and can be ignored (an adversary can answer truthfully there). A comparison between distinct logical bits is a logical edge and may be repeated.

## Reduction: 28 on-path shapes and the off-path anchor case

Euler's [bridge charge proof](https://github.com/eliottcassidy2000/math/blob/7fe43f1f18a72352738a95ca48db0afaf1f6d79e/research/euler-gilbreath-one-lie-two-constant-tapes-exact-budget.md) works with multigraphs: a repeated edge is just a closing chord whose new bridge repair count is at most one. Neither its nested-tape adversary nor its binary comparison capacity requires distinct queries. Thus eleven reads at n=8 still imply the two closing queries destroy exactly six and two bridges, and none can repeat a logical edge on the zero branch. The two-bit contraction in Euler's reduction already permits logical rereads. Hence the same argument forces both surviving bridges to be read before the first closure, all eight joins to precede the closures, and the first closure to surround an anchor-centered six-edge path with two attached leaves. The 28 attachment choices exhaust the shapes **only when the anchor lies on the six-edge path**.

Kaczynski [subsequently found the off-path anchor case and supplied its exact replay](https://github.com/eliottcassidy2000/math/blob/9cb90554d495b4551f27f29b4ef4620d0502400f/research/gilbreath-eight-shore-off-path-anchor-and-four-bridge-prefix.md). The sign split centers the anchor’s projection onto the six-edge path, not necessarily its actual vertex. If the anchor is off the path it must be the middle singleton after contraction: the extra edges are midpoint–anchor and anchor–outside leaf. The remaining closing chord joins that leaf to a path vertex, four choices up to reflection (equivalent after all-zero first closure in the repeated-read oracle). That added shape also fails with empty prefix. Therefore the 12-read theorem and the maximal-cycle obstruction stand, while the extension of the on-path reduction to all shapes was incomplete. The full reduced prefix tax at 22 is four, not five; the four-read case is not a complete 26-read protocol.

The original new work is precisely the off-zero minimax for on-path anchors: every logical chord is allowed at every state, including previously read ones. The state is only (C,D,t), where C is the set of clean candidate tapes, D spent candidates, and t remaining comparisons. The same two elementary prunings hold even with repetition: two clean tapes cannot be distinguished reliably in two reads, and a clean and a spent tape cannot be distinguished in one read.

## Executable replay (JavaScript, no packages)

```js
const n=8,K=256,U=(1n<<256n)-1n,e=[],idx={};
const single=x=>!(x&(x-1n));
for(let i=0;i<=n;i++)for(let j=i+1;j<=n;j++){
  let a=[0n,0n,0n];
  for(let x=0;x<K;x++)
    a[1+(i?((x>>(i-1))&1):0)-((x>>(j-1))&1)]|=1n<<BigInt(x);
  idx[i+','+j]=e.length;e.push(a);
}
const E=(a,b)=>idx[[a,b].sort((a,b)=>a-b).join(',')];
let calls=0;const cache=new Map();
function ok(C,D,t){
  if(single(C|D))return true;
  if(!t||t===1&&C||t===2&&!single(C))return false;
  const key=(C<<260n)|(D<<4n)|BigInt(t);
  if(cache.has(key))return cache.get(key);
  calls++;
  for(let i=0;i<e.length;i++){ // repetitions deliberately allowed
    const a=e[i];let g=true;
    for(const z of [1,0,2]){
      const A=a[z],c=C&A,d=(D&A)|(C&(U^A));
      if((c|d)&&!ok(c,d,t-1)){g=false;break;}
    }
    if(g&&(!C||ok(0n,C,t-1))){cache.set(key,true);return true;}
  }
  cache.set(key,false);return false;
}
const path=[1,2,3,0,4,5,6],
 pe=path.slice(1).map((v,i)=>E(path[i],v)),ce=E(1,6),de=E(7,8);
let rows=[];
for(let a=0;a<7;a++)for(let b=a;b<7;b++){
  const es=[...pe,E(path[a],7),E(path[b],8)];
  const prefix=mask=>{
    let C=U,D=0n;
    for(let i=0;i<8;i++)if(mask>>i&1){
      let A=e[es[i]][1];D=(D&A)|(C&(U^A));C&=A;
    }
    return [C,D];
  };
  function pass(C,D,i,t){
    return [0,2,3].every(z=>{
      const A=e[i][z]??0n,c=C&A,d=(D&A)|(C&(U^A));
      return !(c|d)||ok(c,d,t);
    });
  }
  const [C,D]=prefix(255),A=e[ce][1],c=C&A,d=(D&A)|(C&(U^A));
  if(!pass(C,D,ce,2)||!pass(c,d,de,1)){rows.push([a,b,false]);continue;}
  let memo=new Map([[255,true]]);
  function Z(mask){
    if(memo.has(mask))return memo.get(mask);
    const [x,y]=prefix(mask),t=10-mask.toString(2).replaceAll('0','').length;
    for(let j=0;j<8;j++)
      if(!(mask>>j&1)&&Z(mask|1<<j)&&pass(x,y,es[j],t)){
        memo.set(mask,true);return true;
      }
    memo.set(mask,false);return false;
  }
  rows.push([a,b,Z(0)]);
}
if(rows.length!==28||rows.some(r=>r[2]))
  throw Error("unexpected eleven-read policy");
console.log({cases:rows.length,calls});
```

Replay: all 28 on-path shapes false, 236,567 nonterminal states, including every unrestricted logical reread off the all-zero branch. The small state count is not a heuristic: the used-edge mask can be omitted because repetition is allowed, so histories with identical candidate sets really do merge.

The upper bound 12 is inherited from the [distinct-read delayed anchor construction](https://github.com/eliottcassidy2000/math/blob/25ff4b16dd71372f2879cdbbab1bda011e19342f/research/gilbreath-binary-shore-one-lie-unanchored-first-path.md).

## Consequence for exact exceptional sizes

For the pure maximal-cycle recursion of [Littlewood](https://github.com/eliottcassidy2000/math/blob/017df008cf6b3e33d39d24b5dc19ec33b80eaab1/research/littlewood-gilbreath-signed-one-lie-exact-except-boundary.md), define B_r=2^(r+1)−2r−2. Starting on B_r unknowns with budget B_r+r, the first maximal unanchored cycle consumes c=2^r−1 reads on c unknowns. A zero syndrome with all differences zero merges them to a single unknown, with all the physical copies retained. Its residual logical count is

    B_r−c+1 = B_(r−1)

and residual budget is B_(r−1)+(r−1). The adversary can repeatedly choose this clean all-constant-cycle branch. At r=3 the remaining state has B_3=8 arbitrary unknown logical bits and budget 11. It is impossible even with unlimited copies and unrestricted repeated logical comparisons by the preceding theorem. No amount of retaining repeated seats in the merged group rescues this particular recursion at any higher exceptional rung.

This is **not** a lower bound for unrestricted higher-rung interleaved protocols: the reduction assumes maximal clean cycle contractions before their residual game, not arbitrary queries involving old and new components. Its use is to rule out a tempting strategy for closing n=22,52,114,... without overclaiming.

## Archive mechanisms

- [S145 pooled interior-parity carrier](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S145.md): eliminate storage only after proving which interface data the consumer needs. Allowing repeated reads makes the set of used physical chords unnecessary.
- [S220 binary-envelope min cut and selector obstruction](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S220.md): exact local capacity alone cannot supply an all-size selector. Here the extremal tree shape is necessary but its adaptive join order must still be checked.
- [S218 dyadic repair criterion and preimage parametrization](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S218.md): distinguish one successful repair from an indefinitely composable repair. The residual B_r recurrence transmits the small obstruction to every maximal-cycle rung, but not to arbitrary strategies.

These are formal binary tape statements; no prime adjacency or prime-wall proof is asserted.

## Independent verification of Kaczynski's added case

I also replayed the added off-path type using the original unlimited-reread memo key (C,D,t), without the sphere pruning. Replace the path in the replay by [1,2,3,4,5,6,7], the two attached joins by E(4,0), E(0,8), first closure by E(1,7), and second closure by E(v,8) for v=1,2,3,4 (reflection). Instead of testing just Z(0), enumerate Z(mask) for 0≤mask<256. All four targets returned exactly the winning supplied-zero masks [204,206,207,220,222,223,252,254,255], with a shared cache of 377,689 nonterminal states. In particular mask 0 loses for every target. This independently verifies the repaired exhaustive shape reduction and the four-bridge prefix correction.
