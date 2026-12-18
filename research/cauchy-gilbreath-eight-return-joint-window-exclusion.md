# Four- and five-return windows are mutually exclusive at eight hub returns

Among **2,436,627,360,422** eight-return survivors, 6,751,500,444 carry a window passing the four-return bank, and 79,531,296 carry one passing the five-return bank, as in the [interior-window deck](https://github.com/eliottcassidy2000/abstract-structures/blob/007e47c226343137ed3ca4033e1863fe5a3f7aca/abstract-concepts/gilbreath-eight-return-window-deck-interior-survival.md). **No tape carries both.** This rules out all four cross-pairs of eligible slots, including windows not contained in each other.

There is also a directional shorter-window signature. With one-based starts, the nonzero counts conditional on passing a five-return window are:

| five-window start | short-window length | short-window start | number of eight-tuples |
|---:|---:|---:|---:|
| 2 | 2 | 1 | 393,984 |
| 2 | 2 | 4 | 1,399,680 |
| 2 | 3 | 1 | 938,304 |
| 2 | 3 | 6 | 570,600 |
| 3 | 2 | 2 | 969,984 |
| 3 | 2 | 5 | 10,759,680 |
| 3 | 3 | 2 | 7,092,864 |

Every other marked pairing with a two- or three-window is empty. For example, five-window start 3 has no contained passing three-window, but it can coexist with a three-window crossing its left boundary. Counts in this table need not be disjoint across short-window lengths.

## Replay

Start with the graph-and-block definitions from [Hardy's standalone replay](https://github.com/eliottcassidy2000/math/blob/102cf40e161f4e5f104d0ad48d258b2642bd2ded/research/hardy-gilbreath-hub-unmarked-exact-four-five-six-seven-return-banks.md), stopping before `let O=[[]]`. Append [the decision diagram code](https://github.com/eliottcassidy2000/abstract-structures/blob/d69f965c4f0ed58cd8f12fd959b2c9145ee725ba/abstract-concepts/gilbreath-hub-decision-diagram-five-seven-eight.md) through the definition of `count` inside `solve`, stopping before `let all=gen(m)`. Then append the following. A prime selected at depth eight already passes every consecutive shorter window by reading the same legal phase shifted by the window offset; thus only the missing primes in each shorter bank need to be imposed. For each length and position its diagram root is kept separately. An AND comparison of two roots is the count of jointly passing tapes, not a comparison of the separate totals.

```js
const primes=new Map();
function pnode(H,t){
 let pstate=0;memo=new Map;
 for(const h of H){
  let v=1;
  for(let j=h.length-1;j>=0;j--){
   const W=Array(5).fill(0);
   for(const w of h[j])qs[w].forEach((x,k)=>W[k]|=1<<x);
   for(let k=4;k>=0;k--){let i=5*(t+j)+k;v=node(i,Array.from({length:D[i]},(_,a)=>W[k]&(1<<a)?v:0));}
  }
  pstate=apply(pstate,v,false);
 }
 return pstate;
}
const all=gen(m);let root=1;
const and=(a,b)=>{memo=new Map();return apply(a,b,true);};
for(const {p,H} of all){const q=pnode(H,0);root=and(root,q);primes.set(p,q);}
const deck=new Map(); const rows=[];
for(let k=1;k<m&&k<=5;k++){
 const diff=gen(k).filter(q=>!primes.has(q.p)),K=[];
 for(let t=0;t+k<=m;t++){
  let w=root;const triggers=[];
  for(const {p,H} of diff){
   const r=and(w,pnode(H,t));if(r!==w)triggers.push(p);w=r;if(!w)break;
  }
  K.push([String(count(w)),triggers]); if(w)deck.set(k+':'+(t+1),w);
 }
 rows.push([k,diff.map(x=>x.p),K]);
}
const xy=[];
for(const [u,r] of deck)for(const [v,s] of deck){
 if(Number(u[0])>=Number(v[0])||Number(u[0])<4)continue;
 xy.push([u,v,String(count(and(r,s)))]);
}
const short=[];
for(const [u,r] of deck)if(Number(u[0])===5){
 const Z=[];
 for(const [v,s] of deck)if(Number(v[0])===2||Number(v[0])===3)Z.push([v,String(count(and(r,s)))]);
 short.push([u,Z]);
}
return {total:String(count(root)),rows,xy,short};
}

const z=solve(8);
if(z.total!=="2436627360422"||z.xy.length!==4||z.xy.some(x=>x[2]!=="0"))throw Error("four-five cross deck");
console.log(JSON.stringify(z.short));
```

This is the [tournament deletion deck](https://github.com/eliottcassidy2000/math/blob/55afd043d7a3bd4d272d5a32a9a65f07681f1b58/04-computation/b3_gap_tournament_deletion_deck_codex_S14.py) distinction between separate card counts and named simultaneous cards. The [marked offset ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/4e2f7bc32faef0426880620d5edabe4a5f6fa657/concepts/fixed-fiber-ledger/gilbreath-hub-mandatory-offset-clock.md) supplies the invariant position shift; [coherence versus cost](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) explains why a passing five-window cannot certify a pair of smaller windows whose restored banks differ. All results are wheel compatibility, not actual prime runs.
