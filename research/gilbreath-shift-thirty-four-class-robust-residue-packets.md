# Robustly distinguishing the four heaviest shift-thirty classes

The [two-prime selector](https://github.com/eliottcassidy2000/math/blob/c6b474a15e7f9539e26f7bbd01ccb78d7a2a6e5f/research/gilbreath-shift-thirty-four-repair-classes-two-prime-separator.md) has a sharp limitation: two of the classes differ *only* at 23 on their common pinned coordinates. With raw primes, used at most once each, a single erasure at 23 defeats **every** fixed or adaptive selector. A single adversarial lie also defeats every such selector; the two possible starts can match at every other prime by CRT, so either can imitate the entire other's truthful transcript by changing that one answer.

Here is a precise repair under a different observation model. A direct packet reports the residue modulo a squarefree product of one or two of the six informative primes 17,23,29,31,37,41. We may not query the same packet twice, but two distinct packets may share a prime. A fault affects one whole **packet report**, independently of how other direct packets overlap; an erased packet is identified, and the position of a lie is unknown. This is not a repair if the composite reports merely reuse one cached possibly-wrong raw residue. Membership in the four-class union is promised throughout.

| Unknown lies | Located erasures | Minimum fixed packets | Minimum adaptive packets |
|---:|---:|---:|---:|
| 0 | 1 | 3 | 3 |
| 0 | 2 | 4 | 4 |
| 1 | 0 | 4 | 4 |
| 1 | 1 | 6 | 5 |
| 2 | 0 | 8 | 6 |
| 1 | 2 | 10 | 7 |

For example a one-lie fixed bank is 17·23, 23·31, 23·37, and 31. Adaptive selection is not a shortcut for one unlocated lie alone, but saves three reports for a lie and two erasures.

**Fixed proof.** The six pairs of classes have unavoidable separating prime sets
```
{31,37}, {17,29,31}, {23}, {17,29,31}, {23,31}, {17,23,29,31,41}.
```
Every other coordinate can be made equal for that pair simultaneously by CRT. For any fixed menu, its minimum report distance between two classes is therefore the count of packets touching that pair's set. It must reach d=2l+e+1 to tolerate l lies and e erasures. To supply distance d to each of {23} and {31,37} requires at least 2d−2 packets: only the two packets (23,31) and (23,37) can contribute to both demands. At d=2 there cannot be two packets that each separate every pair, since (23,31) is the only such packet. Explicit menus reach the bounds for d=2,3,4,5,6:
```
d=2: (23), (23,31), (31)
d=3: (17,23), (23,31), (23,37), (31)
d=4: (17,23), (17,31), (23), (23,31), (23,37), (31)
d=5: (17,23), (17,31), (23), (23,29), (23,31), (23,37), (31), (37)
d=6: (17,23), (17,31), (17,37), (23), (23,29), (23,31), (23,37), (23,41), (31), (37)
```
The largest possible distance is six because only six admissible packets contain 23.

**Adaptive proof.** Replace unpinned-coordinate values not used by any pinned class with a single symbol. For a worst-case lower bound it is enough to allow one fixed representative of that symbol; for the upper bound compression can only hide faults, never increase their number. There are just 12 possible marked worlds (three possible values of the one unpinned coordinate in each class). Keep separate masks for worlds whose transcript uses 0,1,... lies, plus the packets already used and erasures left. An answer with truth set Q sends layer i to (layer_i ∩ Q) ∪ (layer_(i−1)∖Q). Erasure keeps the layer masks unchanged and decrements its count. An invalid report is also allowed as a lie, with Q empty. A branch ends only when all remaining worlds have one class label. Memoized recursion over each fresh packet and every possible answer gives the displayed exact budgets. The replay checks one less than the minimum and the minimum in every case. This is a protected read on the conditional wheel union, not a test of endpoint primality or a proof of Gilbreath.

```js
const P=[17,23,29,31,37,41];
const A=[[10,14,10,20,29,null],[10,14,10,16,33,null],[4,14,28,3,null,13],[10,2,10,20,null,19]];
const W=[];
for(let i=0;i<4;i++){
 const j=A[i].indexOf(null);
 for(const x of new Set(A.map(v=>v[j]??"*"))){
  const u=A[i].slice();u[j]=x;W.push({i,u});
 }
}
const X=P.flatMap((p,i)=>[[i],...P.slice(i+1).map((_,j)=>[i+j+1,i])]);
const Y=X.map(Q=>{const H={};W.forEach(({u},i)=>{const k=Q.map(q=>u[q]).join(",");H[k]=(H[k]??0)|(1<<i)});return [0,...Object.values(H)];});

function solve(W,X,Y,d,L,E){
 const all=(1<<W.length)-1, cl=Array.from({length:4},(_,j)=>W.reduce((s,x,i)=>s|(x.i===j?1<<i:0),0)), m=new Map();
 function go(S,mask,t,e){
  const union=S.reduce((a,b)=>a|b,0);if(cl.some(q=>(union&~q)===0))return -2;
  if(!t)return -1;const h=[...S,mask,t,e].join();if(m.has(h))return m.get(h);
  for(let j=0;j<X.length;j++)if(!(mask>>j&1)){
   const nm=mask|(1<<j);
   if(e&&go(S,nm,t-1,e-1)===-1)continue;
   let ok=true;
   for(const x of Y[j]) {
    const r=S.map((z,i)=>(z&x)|(i?S[i-1]&~x:0));
    if(r.some(z=>z)&&go(r,nm,t-1,e)===-1){ok=false;break}
   }
   if(ok){m.set(h,j);return j;}
  }
  m.set(h,-1);return -1;
 }
 const S=[all,...Array(L).fill(0)], j=go(S,0,d,E);return {yes:j>=0,root:X[j],states:m.size};
}
for(const [l,e,d] of [[0,1,3],[0,2,4],[1,0,4],[1,1,5],[2,0,6],[1,2,7]])if(solve(W,X,Y,d-1,l,e).yes||!solve(W,X,Y,d,l,e).yes)throw Error([l,e,d]);

```
