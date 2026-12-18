# The unique triple describes every inconsistent seven-return prime bank

At seven cap-291 hub returns, a bank of individually permissive primes is incompatible **if and only if it contains all three of 199, 241 and 263**. The [earlier census](https://github.com/eliottcassidy2000/math/blob/6bf2c2b5ad56f43a309b6c68ba287f2819db7cea/research/gilbreath-hub-depth-four-seven-joint-prime-banks.md) showed the triple was inconsistent and every pair was consistent. The new witnesses exclude *all* alternative minimal obstructions, not just other triples.

## Three witnesses for all proper omissions

Number the physical words starting at zero in the order of the [five-block compiler](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). Each tuple below fails the named prime and passes every other individually permissive prime:

| Omitted prime | Ordered seven-word witness |
|---:|---|
| 199 | 0,3,24,0,1,20,24 |
| 241 | 31,3,24,0,73,20,0 |
| 263 | 31,15,24,2,73,20,0 |

The 158 nonautomatic new primes are the ones at most 1261 that individually allow some whole seven-return tuple. Larger primes cannot cover all residues with at most 1261 endpoints. These three witnesses thus settle all subsets of the individually permissive bank. The base-wheel primes are already handled by the return compiler.

## The two physical conflicts

The only permissible start residues for 199 and 263 are 25 and 32, respectively. At 241 there are exactly two starts, 16 and 198. Number the five choice blocks per return consecutively, starting at global block 1. The intersection for each possible 241 phase has exactly one empty block:

| Start mod 241 | Empty block | Choices at 199 | Choices at 241 | Choices at 263 |
|---:|---:|---|---|---|
| 16 | 20 (return 4, block 5) | 0,1,2 | 2 | 0,1 |
| 198 | 2 (return 1, block 2) | 2 | 0 | 0,1,2 |

The first branch clashes with 263, and the second clashes with 199. No block alone detects incompatibility when the 241 phase is unmarked: deleting either of the two displayed block tests leaves the corresponding branch nonempty at every other block. Thus the minimum fixed certificate in named choice blocks is two, and the pair of blocks is unique. The three-prime obstruction is about the *same* phase of 241 carrying two physical choices, not a three-prime clash at one block.

## Replay

Generate O (the 108 word offset lists) from the linked compiler in nested block order, as in the previous census. For each p and starting residue r, build the set of allowed IDs at each of the seven slots. Do not merge the starts before testing a tuple.

```js
function collect(O,m){
const P=[];for(let i=2;i<=180*m+1;i++)if(P.every(p=>i%p))P.push(i);
return P.filter(p=>60060%p).flatMap(p=>{
const R=Array.from({length:p},()=>[]);
O.forEach((word,i)=>{const bad=new Uint8Array(p);for(const o of word)bad[(p-o%p)%p]=1;for(let r=0;r<p;r++)if(!bad[r])R[r].push(i)});
const H=R.map((_,r)=>Array.from({length:m},(_,j)=>R[(r+60060*j)%p])).filter(X=>X.every(q=>q.length));
const n=H.reduce((s,X)=>s+X.reduce((s,L)=>s*L.length,1),0);return n?[{p,H,n}]:[];
}).sort((x,y)=>x.n-y.n||x.p-y.p);
}
const P=collect(O,7);
const witness=[[199,[0,3,24,0,1,20,24]],
 [241,[31,3,24,0,73,20,0]],[263,[31,15,24,2,73,20,0]]];
if(P.length!==158)throw Error('bank count');
for(const [p,w] of witness){
 const bad=P.filter(x=>!x.H.some(A=>A.every((L,j)=>L.includes(w[j])))).map(x=>x.p);
 if(bad.join()!==String(p))throw Error('private omission witness');
}
const rad=[3,3,2,2,3],div=[36,12,6,3,1];
function phases(p){
 const R=Array.from({length:p},()=>[]);
 O.forEach((W,i)=>{const ban=new Uint8Array(p);for(const o of W)ban[(p-o%p)%p]=1;
   for(let r=0;r<p;r++)if(!ban[r])R[r].push(i);});
 return R.flatMap((_,r)=>{
   const H=Array.from({length:7},(_,j)=>R[(r+60060*j)%p]);
   if(!H.every(x=>x.length))return [];
   const M=H.flatMap(L=>rad.map((d,j)=>L.reduce((s,x)=>s|1<<(Math.floor(x/div[j])%d),0)));
   return [{r,M}];
 });
}
const [U,V,W]=[199,241,263].map(phases);
if(U.map(x=>x.r).join()!=='25'||V.map(x=>x.r).join()!=='16,198'||W.map(x=>x.r).join()!=='32')throw Error('phase');
const result=V.map(y=>U[0].M.flatMap((x,i)=>{
 const z=W[0].M[i],v=y.M[i];return x&v&z?[]:[[i+1,x,v,z]];
}));
if(JSON.stringify(result)!=='[[[20,7,4,3]],[[2,4,1,7]]]')throw Error('block masks');
```

This is a complete phase-compatibility statement for the fixed cap-291 hub and depth. It does not predict actual consecutive primes or settle the leading Gilbreath boundary.
