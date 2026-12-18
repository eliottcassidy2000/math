# Nine-return hub words have genuine four-window incompatibilities

A window mark is (length,start), zero-based, tested against its own individually permissive prime bank. A set of marks passes if one and the same full-bank survivor of the long depth satisfies all those windows. Extending the [crossing deck](https://github.com/eliottcassidy2000/math/blob/ac31a50085e4d6b613693063fcbba61b79d1dc84/research/hardy-gilbreath-hub-crossing-joint-window-deck.md), the family of passing sets is an exact simplicial complex. For the tested length selections its numbers are:

| Whole depth | Short lengths tested | Passing marks, pairs, triples, quadruples | Minimal failing pairs, triples, quadruples |
| ---: | :--- | :--- | :--- |
| 8 | 2,3,4,5 | 15,53,51,11 | 52,6,0 |
| 9 | 3,4,5 | 13,31,23,2 | 47,3,3 |
| 10 | 3,4,5 | 8,19,16,4 | 9,0,0 |
| 13 | 8,9,10 | 9,12,1,0 | 24,1,0 |

Counts are after discarding marks that are impossible individually. There are no larger passing sets or minimal failures in these four complexes. In particular, pairwise compatibility is sufficient in the displayed ten-return complex, but **even testing every triple fails** at nine returns. Precisely these three four-mark banks fail with every proper subbank passing:

    (3,0) (3,2) (3,4) (5,4)
    (3,0) (3,2) (3,6) (5,4)
    (3,0) (3,4) (3,6) (4,3)

This is a distinct higher-order obstruction from the bad sets of *primes*: the four objects here are physical interval tests, each containing an entire bank of primes. It is analogous to retaining isolated triangular faces while losing their tetrahedron; the face information alone cannot reconstruct the full compatibility structure.

## Exact algorithm and replay

Generate `blocks` from the [five-block basis](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md) and load `prepare` and `witness` from the [full-bank replay](https://github.com/eliottcassidy2000/math/blob/df079f5700c78c530b6bdc8b402ffe43062f8965/research/weil-gilbreath-hub-depth-reentry-through-thirty.md). Replace its trailing tests with the code below. Shift each short mask into its named long coordinates, leaving all other factors unrestricted. Test the product intersections, memoize mark sets, and recurse only on passing sets. Test a candidate minimal failure only if every deletion is already passing or verifies as passing when queried. A set with a failed subset cannot be minimal and cannot have passing supersets, so the pruning is exact. For each four-mark failure the four attaining proper triples are independently checked against the raw endpoint offsets.

```js
const cache=new Map();
const get=m=>{if(!cache.has(m))cache.set(m,prepare(blocks,m));return cache.get(m);};
function lift(n,m,s){
 const L=get(n),K=get(m),sh=BigInt(15*s),all=K.whole<<sh,ext=L.whole^all;
 return K.banks.map(([p,H])=>[p,H.map(b=>ext|(b<<sh))]);
}
function win(n,W){
 const S=get(n);return witness({...S,banks:[...S.banks,...W.flatMap(([m,j])=>lift(n,m,j))]},200000);
}

function check(n,S,good){
 const [w]=win(n,S);
 if(w==="cap"||(w!=="0")!==good)throw Error(JSON.stringify([n,S,w]));
 if(!good)return;
 const digits=w.split("").reverse().map(Number),W=[];
 for(let j=0;j<n;j++){
  const O=new Set();let at=5*j;
  for(const B of blocks){
   const a=B.length===1?0:[0,1,2].find(i=>digits[at]&(1<<i));
   if(B.length>1)at++;
   for(const o of B[a])O.add(o);
  }
  W.push([...O]);
 }
 for(const [m,s] of [[n,0],...S]){
  const D=new Set();for(let j=0;j<m;j++)for(const x of W[j+s])D.add(x+60060*j);
  for(const [p] of get(m).banks)
   if(new Set([...D].map(o=>o%p)).size===p)throw Error("bad concrete witness");
 }
}

function nerve(n,ls){
 const V=[],pass=W=>{const x=win(n,W)[0];if(x==="cap")throw Error("cap");return x!=="0";};
 for(const l of ls)for(let s=0;s<=n-l;s++)if(pass([[l,s]]))V.push([l,s]);
 const K=new Map([[0,true]]),minimal=[],counts=[1], tests=[];
 const ok=M=>{if(!K.has(M))K.set(M,pass(V.filter((_,i)=>M&(1<<i))));return K.get(M);};
 const digits=M=>V.filter((_,i)=>M&(1<<i));
 function go(M,i,k){for(let j=i;j<V.length;j++){const N=M|(1<<j);
   if(V.some((_,s)=>s!==j&&(M&(1<<s))&&!ok(N^(1<<s))))continue;
   tests[k+1]=(tests[k+1]??0)+1;
   if(!ok(N)){minimal.push(digits(N));continue;}counts[k+1]=(counts[k+1]??0)+1;go(N,j+1,k+1);
 }}
 go(0,0,0);return {V,counts,minimal,tests};
}

const stats=[
 [8,[2,3,4,5],[1,15,53,51,11],[52,6]],
 [9,[3,4,5],[1,13,31,23,2],[47,3,3]],
 [10,[3,4,5],[1,8,19,16,4],[9]],
 [13,[8,9,10],[1,9,12,1],[24,1]]
];
const Q=[[[3,0],[3,2],[3,4],[5,4]],[[3,0],[3,2],[3,6],[5,4]],[[3,0],[3,4],[3,6],[4,3]]];
const ser=JSON.stringify;
for(const [n,L,faces,miss] of stats){
 const A=nerve(n,L);
 const a=Array.from({length:miss.length},(_,i)=>A.minimal.filter(x=>x.length===i+2).length);
 if(ser(A.counts)!==ser(faces)||ser(a)!==ser(miss)||a.reduce((s,x)=>s+x,0)!==A.minimal.length)throw Error("census");
 if(n===9&&ser(A.minimal.filter(x=>x.length===4))!==ser(Q))throw Error("four-window set");
}
for(const S of Q){check(9,S,false);for(let i=0;i<S.length;i++)check(9,S.filter((_,j)=>j!==i),true);}
console.log("Nerve and direct offset tests passed.");
```

This specifies a finite wheel model, not a statement about actual prime runs or the Gilbreath boundary.
