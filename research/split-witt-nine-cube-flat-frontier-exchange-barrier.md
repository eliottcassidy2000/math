# The ninth cube is flat, but the maximal isolated bank takes four exchanges to leave

In dimension nine the full at-least-mark frontier is simple: **40 centers for every requirement from 0 to 40 marks**. Each parity shore punctures to an eight-bit distance-three code, so has at most 20 centers. Conversely the classical nine-bit 40-word distance-three code has every center marked. Both classical inputs come from [Östergård–Baicheva–Kolev's classification and data](https://users.aalto.fi/~pat/72.html). Compare [the nonflat eight-cube frontier](https://github.com/eliottcassidy2000/math/blob/27034ee395303d7d3ea35781eb4c991c6c31f061/research/split-witt-eight-cube-complete-frontier-and-one-sided-extension.md) and [Weil's deletion line at dimension ten](https://github.com/eliottcassidy2000/math/blob/654bd8507f205a930ec3ec32ac93cf9a40c80cfb/research/weil-split-witt-ten-cube-complete-mixed-frontier.md).

There is nevertheless a nontrivial exchange barrier. From the unique all-marked 40-word type, the minimum number of deletions (with the same number of insertions) to reach any *different* legal 40-center board is **four**. The fixed named parent has exactly eight boards at distance four, all with four contacts and hence 32 marked centers. At distance five it has 64 boards, all with five contacts. Separately, **no 40-center board has exactly one contact**, even far from this parent. Thus 38 isolated centers can be *designated* (in an all-isolated bank), but cannot be the actual count of isolated centers of a saturated board.

## Rank-one extension test against the named parent

For each outside word x let B(x) be its set of distance-two blockers in the parent C. This is the exact obstruction against old words: x is distinct from the parent, and all pairs of odd distance ≥1 are allowed at this step. Cross-contact multiplicity is automatically at most one in each direction when distance two is absent, since two different neighbors of a cube vertex have mutual distance two. For any deletion set D, admissible new words are exactly those with B(x)⊆D, subject to mutual distances not two and a final 20+20 shore balance (forced by saturation).

The blocker inventory is exact: 96 words require two deletions, 256 require three, 120 require four. Enumerate only supersets of individual blocker sets; for each candidate deletion set, check the residual insertion clique. At four deletions a named witness deletes (7,351,388,410) and inserts (4,87,346,400). This method does not search through all 40-sets again. The all-marked parent is unique up to full cube isometry, so the minimum exchange barrier is independent of the chosen copy.

For the separate global one-contact exclusion, delete one endpoint of the alleged contact. This leaves a [39-word distance-three code](https://users.aalto.fi/~pat/opt/39.txt), and there are exactly three isometry classes. Each has a **unique** compatible addition even when contacts are allowed. The respective additions (in the source coordinates) are 139,141,201, and each has no contacts. The short replay below uses the source representatives in hexadecimal. A proof using only the neighborhood test is conditional on the published classical classification, not a separate reclassification.

## Replay

```js
const decode=t=>t.split(" ").map(x=>parseInt(x,16));
const C=decode("0 7 19 2a 3f 55 5a 63 6d 70 8e 93 a1 b6 b8 c2 c9 dc e4 fb 10b 116 125 133 13c 141 14c 15f 166 179 184 19a 19d 1a2 1af 1c7 1d0 1e8 1f5 1fe");
function exchange(C,k){
 const f=i=>{let c=0;for(;i;i&=i-1)c++;return c};
 const M=new Map, one=i=>1n<<BigInt(i);
 function reg(x,h,left,from){if(!left){const a=M.get(h);if(a)a.push(x);else M.set(h,[x]);return;}for(let i=from;i<C.length;i++)if(!(h&one(i)))reg(x,h|one(i),left-1,i+1);}
 const D=Array.from({length:512},(_,x)=>x).filter(x=>!C.includes(x)).map(x=>[x,C.map((v,i)=>f(v^x)===2?i:-1).filter(i=>i>=0)]);
 const hist={};for(const [x,N] of D){if(N.length<=k)reg(x,N.reduce((a,i)=>a|one(i),0n),k-N.length,0);hist[N.length]=(hist[N.length]??0)+1}
 let eligible=0, yes=0;const counts={}; const witnesses={};
 function rec(L,T,K,need,ret,del){
  if(!K){if(need)return;yes++;const c=T.reduce((s,x,i)=>s+ret.filter(y=>f(x^y)===1).length+T.slice(i+1).filter(y=>f(x^y)===1).length,0);counts[c]=(counts[c]??0)+1;witnesses[c]??={del,T};return;}
  for(let i=0;i+K<=L.length;i++){const x=L[i],nn=need-f(x)%2;if(nn<0||nn>=K)continue;rec(L.slice(i+1).filter(y=>f(x^y)!==2),[...T,x],K-1,nn,ret,del);}
 }
 for(const [y,L] of M){if(L.length<k)continue;eligible++;const del=C.filter((_,i)=>y&one(i)), ret=C.filter((_,i)=>!(y&one(i)));rec(L,[],k,del.reduce((s,w)=>s+f(w)%2,0),ret,del);}
 return {boards:yes,lists:eligible,counts,witnesses,hist};
}
const wants=[[0,0],[0,0],[0,0],[8,4],[64,5]];
for(const [j,[boards,ct]] of wants.entries()){
 const q=exchange(C,j+1);
 if(q.boards!==boards||(boards&&q.counts[ct]!==boards))throw Error(JSON.stringify(q));
}
const data39=[
 decode("0 7 19 2a 3f 55 5a 63 6d 70 96 a5 b3 bc c1 cc df e6 f9 10e 113 121 136 138 142 149 15c 164 17b 184 19a 19d 1a2 1af 1c7 1d0 1e8 1f5 1fe"),
 decode("0 7 19 2a 3f 55 5a 63 6d 70 93 9e a1 b4 c4 cb ee f7 f9 10b 112 11c 124 131 141 14e 168 176 17b 186 188 195 1af 1ba 1d0 1df 1e2 1e5 1fc"),
 decode("0 7 19 2a 3f 55 5a 63 6d 70 8e 93 a1 b6 b8 c2 dc e4 fb 10b 116 125 133 13c 141 14c 15f 166 179 184 19a 19d 1a2 1af 1c7 1d0 1e8 1f5 1fe")
];
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
for(const [j,A] of data39.entries()){
 const plus=Array.from({length:512},(_,x)=>x).filter(x=>A.every(y=>pop(x^y)!==2&&x!==y));
 if(plus.length!==1||plus[0]!==[139,141,201][j]||A.some(y=>pop(plus[0]^y)===1))throw Error(j);
}
```

This studies finite geometric comparison and not arithmetic gluing. It distinguishes a flat scalar optimum from the exchange geometry and the actual isolation count.
