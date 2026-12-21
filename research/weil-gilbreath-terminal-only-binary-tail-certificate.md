# Exact terminal-only universal binary tails: seven bits can be necessary

The [all-exit test](https://github.com/eliottcassidy2000/math/blob/8b0114214271e1106387a898f2ed0789f6bc6fbf/research/weil-gilbreath-empty-cut-is-universal-binary-suffix.md) needs only the empty cut. Motivated by the [terminal-only wheel distinction](https://github.com/eliottcassidy2000/math/blob/779f882b54d6e3839d2931826d023f798a7dd144/research/erdos-gilbreath-terminal-19-guards-29-pinned-witnesses.md), consider instead **one final coordinate**: for a given current exit vector v of length k, require its last coordinate to remain binary after every finite unread binary suffix, including empty. Earlier exits may be nonbinary. Here are the exact counts of universally safe **exit vectors** (not raw layer states) and worst shortest failing suffix lengths:
```
k                   1   2   3   4    5
safe exit vectors    2   5  15  72  332
worst shortest bad   0   1   3   3    7
```
For example `(2,1)` is safe for the final exit despite the first exit already being 2. By contrast `(3,6,3,1,1)` passes every binary suffix of length at most six and fails on seven zeros, yielding `(3,3,3,2,2)`.

## Finite state reduction without a height assumption

One old bit b updates the exit vector by a left-to-right fold: `w_0=b`, `w_i=|w_(i-1)-v_i|` for i from 1 to k. The exact inverse alternatives for fixed w are `v_i=w_(i-1)+w_i` and, when nonnegative, `v_i=w_(i-1)-w_i`. Both signs must be retained; no backward magnitude identity is used.

If the final coordinate is binary along the initial state and its first k−1 zero-driven successors, the state at time k−1 lies in the finite box
`0<=v_i<=2^(k-i)`.
Indeed `w_(i-1)<=w_i+v_i`: one step of time turns two bounds of 1 on the last coordinate into a bound of 2 on the penultimate coordinate. Repeat this up the coordinate chain with the same sliding time interval. Thus every universal state lies among the (k−1)-fold zero-preimages of this box, retaining terminal binary at every intermediate state. Conversely every state in this candidate set passes every zero word of length at most k−1; outside it some such zero word fails. Starting with the finite candidate set, discard any state whose 0- or 1-successor has already been discarded or was never a candidate. The fixed point exactly recognizes terminal safety. A failing state is either outside the candidate set (short zero witness) or is removed at a finite stage. For the latter, breadth-first suffix replay yields the true shortest failure length.

This folds a one-sided Ferrers boundary, then retains named observations like the [ranked CRT guard bank](https://github.com/eliottcassidy2000/abstract-structures/blob/fef195b2f099a2e749e2ec1b402404bb7f896ea9/concepts/marked-path-jet-comparison/gilbreath-three-gap-full-guard-width-frontier.md). The earlier all-exit closed class and this terminal-only fixed point are different choices of observations on the same integer object. It is a theorem on unread binary tails, not on the production of binary tails by actual primes.

```js
const test=(k)=>{
 const F=(t,b)=>t.map(x=>b=Math.abs(b-x));
 const key=x=>x.join(",");
 let C=[[]];
 for(let i=0;i<k;i++)C=C.flatMap(u=>Array.from({length:1+2**(k-1-i)},(_,j)=>[...u,j]));
 const counts=[C.length];
 for(let t=1;t<k;t++){
  const W=new Map();
  for(const u of C){
   function extend(i,p){if(i===k){const s=key(p);if(!W.has(s))W.set(s,p.slice());return;}
    const base=i?u[i-1]:0, r=u[i];
    p.push(base+r);extend(i+1,p);p.pop();if(r&&base>=r){p.push(base-r);extend(i+1,p);p.pop();}
   }extend(0,[]);
  }
  C=[...W.values()].filter(v=>v[k-1]<=1);
  counts.push(C.length);
 }
 const set=new Map(C.map((u,i)=>[key(u),i])),g=C.map(u=>[set.get(key(F(u,0))),set.get(key(F(u,1)))]),
 keep=new Uint8Array(C.length).fill(1),drop=[];
 for(;;){const R=[];for(let i=0;i<C.length;i++)if(keep[i]&&g[i].some(j=>j===undefined||!keep[j]))R.push(i);if(!R.length)break;for(const i of R)keep[i]=0;drop.push(R.length);}
 const S=C.filter((_,i)=>keep[i]);
 const profiles=S.reduce((R,u)=>R.map((r,i)=>Math.max(r,u[i])),Array(k).fill(0));
 const bad=C.filter((_,i)=>!keep[i]); const depth=[]; let witness; for(const v of bad){let A=[v],t=0;while(!A.some(u=>u[k-1]>1)){A=A.flatMap(u=>[F(u,0),F(u,1)]);t++;}depth[t]=(depth[t]??0)+1;if(!witness||t>witness[0])witness=[t,v];} return {k,counts,drop,depth,witness,safe:S.length,profiles,example:S.find(v=>v[0]===profiles[0]),states:k<=3?S:undefined};
};
const X=Array.from({length:5},(_,i)=>test(i+1));
const max=X.map(x=>Math.max(0,x.k-1,x.witness?.[0]??0));
if(X.map(x=>x.safe).join()!=="2,5,15,72,332"||max.join()!=="0,1,3,3,7"||
 X[4].witness[1].join()!=="3,6,3,1,1")throw Error("terminal replay");
console.log(X,max);
```
