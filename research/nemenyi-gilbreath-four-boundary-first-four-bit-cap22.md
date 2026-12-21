# The first four-bit cap for four marked Gilbreath boundary cells is 22

Use the [exact skew-boundary observer](https://github.com/eliottcassidy2000/math/blob/20ee0bb19d12baada0329752c78abea09681625c/research/euler-gilbreath-many-marks-next-driver-candidate-cap.md), [the cap-24 witness](https://github.com/eliottcassidy2000/math/blob/c57dddf28bd227afdae56d3d91cf679489c5ed32/research/cauchy-gilbreath-four-boundary-cap24-adaptive-digit-obstruction.md), and [the dyadic cap-32 witness](https://github.com/eliottcassidy2000/math/blob/49400760d113005f1a315868ad090b7da2d2944d/research/nemenyi-gilbreath-four-mark-adaptive-driver-digit-obstruction.md). In this model the four initial strict values are known, followed only by 0 or the cap, and the decoder sees the exact prior outer drivers. Among even caps, **22 is the first to force four adaptive next-output digit reads**. In particular cap18 and cap20 never force four, no matter how long the exact outer history is. The claim is for this observation model, not for prime inputs.

## Exact cap22 witness

Use known marks (5,18,20,20) and common outer history
```
5,13,11,9 | 9,9,7,5,5,5,3,1.
```
The next outer value ranges over precisely {1,3,5,9,11,17}, by direct enumeration of all 512 nine-extreme tails. One witness word per value, where 1 means source 22:
```
000011110  -> 1
010101000  -> 3
010101001  -> 5
100110010  -> 9
010101011  -> 11
000011111  -> 17
```
The low bit is already known (odd). Divide after deleting it to get {0,1,2,4,5,8}. Querying high bit 1 or 3 first isolates one value, leaving five values and thus requiring three more questions on that branch. Querying bit 0 leaves the four-way branch {0,2,4,8}; querying bit 2 leaves {0,1,2,8}. Either branch is a binary star and forces all its three remaining digits. Four digits suffice since all actual values are below 32 and parity is known. Odd caps always need at most one bit by Pascal inversion. Even caps ≤16 have at most three unknown bit positions because a cone with a strict mark cannot reach its cap, and its low bit is known from the initial marks.

## Exhaustive closure at 18 and 20

Encode the observer's currently possible numeric states as a sorted finite set. For each state take both extremal policy updates, group by their next observed outer value, and deduplicate the resulting state sets. Start from all singleton skew states from four strict marks. This breadth-first search reaches a fixed point, not a bounded-depth cutoff. The two successive exact totals are:
```
cap 18: 23,030 different initial states; 29,608 reachable sets; max six next values
cap 20: 35,095 different initial states; 43,872 reachable sets; max six next values
```
A binary digit decision-tree test on every next-value set finds depth at most three for both caps. For reproduction, the following uses four unknown bits after deleting the known parity. It detects the explicit cap-22 obstruction too (or possibly an equivalent history if enumeration order changes).

```js
function audit(C) {
  const K=C+1, K3=K**3, pack=(a,b,c,d)=>((a*K+b)*K+c)*K+d;
  const next=[new Int32Array(K**4),new Int32Array(K**4)];
  for(let a=0;a<K;a++) for(let b=0;b<K;b++)
  for(let c=0;c<K;c++) for(let d=0;d<K;d++) for(let e=0;e<2;e++){
    let z=e?C-d:d, y=Math.abs(c-z), x=Math.abs(b-y);
    next[e][pack(a,b,c,d)]=pack(Math.abs(a-x),x,y,z);
  }
  const roots=new Set(), todo=[], seen=new Set(), memo=new Map();
  for(let a=1;a<C;a++) for(let b=1;b<C;b++)
  for(let c=1;c<C;c++) for(let d=1;d<C;d++){
    const x=Math.abs(a-b), y=Math.abs(b-c), z=Math.abs(c-d);
    roots.add(pack(Math.abs(Math.abs(x-y)-Math.abs(y-z)),Math.abs(y-z),z,d));
  }
  function add(S) { const key=S.join();
    if(!seen.has(key)){seen.add(key);todo.push(S);}
  }
  for(const v of roots) add([v]);
  function fits(mask,bits,t) {
    if(!(mask&(mask-1)))return true;
    if(!t)return false;
    const key=(mask<<7)|(bits<<3)|t;
    if(memo.has(key))return memo.get(key);
    for(let i=0;i<4;i++)if(bits>>i&1){
      let a=0,b=0;
      for(let v=0;v<16;v++)if(mask>>v&1){if(v>>i&1)b|=1<<v;else a|=1<<v;}
      if(a&&b&&fits(a,bits^(1<<i),t-1)&&fits(b,bits^(1<<i),t-1)){
        memo.set(key,true);return true;
      }
    }
    memo.set(key,false);return false;
  }
  let max=0;
  for(let j=0;j<todo.length;j++){
    const G=new Map();let mask=0, parity=-1;
    for(const v of todo[j]) for(const t of next){
      const w=t[v], o=Math.floor(w/K3);
      if(parity===-1)parity=o&1;
      if((o&1)!==parity)throw Error("outer parity");
      mask|=1<<(o>>1);
      if(!G.has(o))G.set(o,new Set());G.get(o).add(w);
    }
    max=Math.max(max,G.size);
    if(G.size>=5&&!fits(mask,15,3))return {C,needsFour:true,outputs:[...G.keys()]};
    for(const S of G.values())add([...S].sort((a,b)=>a-b));
  }
  return {C,roots:roots.size,sets:todo.length,max,needsFour:false};
}
console.log([18,20,22].map(audit));
```

This settles the first cap of onset, not the universal optimum above cap 32. The onset separates the number of reachable candidate heights from the number of digits required to distinguish them.
