# Residue-read fault costs on three actual-prime Gilbreath cubes

Take the 24 consecutive-prime windows in the verified phase banks [11,309 and 14,389](https://github.com/eliottcassidy2000/math/blob/2117e46993aaa0318d2c15e7977aeae97cca2ee2/research/hadamard-gilbreath-two-full-consecutive-prime-cubes-mod30030.md) and [16,391](https://github.com/eliottcassidy2000/math/blob/1e22a1df4d59ee21d531ddc0bdd0edb6d84916d2/research/cauchy-gilbreath-actual-prime-switch-cube-common-mod30030.md), all mod 30,030. The exact start is hidden, but it is promised to be one of these windows. A probe asks one equality n≡r mod p at or below the prime cap. Distinct syntactic queries with identical answer columns on the promised list count as the same probe and cannot be reread.

| Cap | Minimum distance available using all columns | Adaptive reads for 0,1,… announced erasures | Fixed reads for distances 1,2,… |
|---:|---:|---|---|
| 17 | 0 | impossible even clean | impossible even clean |
| 19 | 2 | 5, 6 | 9, 17 |
| 23 | 2 | 4, 6 | 7, 15 |
| 29 | 3 | 4, 6, 7 | 7, 13, 21 |
| 31 | 4 | 4, 6, 7, 8 | 7, 13, 19, 26 |
| 37 | 5 | 4, 6, 7, 8, 10 | not optimized here |

For fixed banks require opposite-apex distance 2t+e+1 to tolerate t silent errors and e known erasures. **Adding the third cube makes one silent error impossible through 23** without repeats, even though it was possible on the 16-window list. Two windows in the 16,391 phase, starting **259897384121** and **384553806011**, have opposite apex and differ only on the columns n≡5 and n≡15 (mod 17) among all allowed columns through 23. The first prime cap which admits one silent error is 29 (21 fixed queries); the first admitting one silent error plus one erasure is 31 (26 fixed queries). These impossibility thresholds apply even to adaptive strategies by constructing one shared corrupted transcript on the full bank. The table does not optimize adaptive silent-error queries above the thresholds.

## Replay

```js
const N=[384948455189,64339406429,55618694429,264471398489,6876370799,103058106449,1421961839,189607389269,192201503869,112292574769,22644496249,642547329799,97648415239,415764553579,34474094029,70160725009,616190811611,122723917691,259897384121,32398902911,659996893931,384553806011,18404142131,396586977161];
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43], W=(1<<24)-1;
const parity=i=>(i^(i>>1)^(i>>2))&1;
const A=N.reduce((s,_,i)=>s+(parity(i&7)<<i),0);
const pop=n=>{let t=0;while(n){n&=n-1n;t++;}return t;};
for(const [cap,dist,awin,fwin] of [
  [17,0,[],[]],[19,2,[5,6],[9,17]],[23,2,[4,6],[7,15]],
  [29,3,[4,6,7],[7,13,21]],[31,4,[4,6,7,8],[7,13,19,26]],
  [37,5,[4,6,7,8,10],[]]
]){
  const C=[...new Set(P.filter(p=>p<=cap).flatMap(p=>Array.from(
    {length:p},(_,r)=>N.reduce((s,n,i)=>s+((n%p===r)<<i),0))))].filter(x=>x&&x!==W);
  const ts=C.map((_,i)=>1n<<BigInt(i)), memo=new Map();
  const pair=[];
  for(let i=0;i<24;i++)for(let j=i+1;j<24;j++)if((A>>i^A>>j)&1)
    pair.push(C.reduce((s,x,k)=>s+(((x>>i^x>>j)&1)?ts[k]:0n),0n));
  if(Math.min(...pair.map(pop))!==dist)throw Error("distance");
  const D=[...new Set(pair)].filter((x,_,a)=>!a.some(y=>x!==y&&(x&y)===y));
  function adaptive(S,d,e,B) {
    if(!(S&A)||!(S&(W^A)))return true;
    if(d<=e)return false;
    const key=S+":"+d+":"+e+":"+B;if(memo.has(key))return memo.get(key);
    for(let i=0;i<C.length;i++) {
      const T=S&C[i];if(!T||T===S||(B&ts[i]))continue;
      if(adaptive(T,d-1,e,B)&&adaptive(S^T,d-1,e,B)
          &&(!e||adaptive(S,d-1,e-1,B|ts[i]))) {
        memo.set(key,true);return true;
      }
    }
    memo.set(key,false);return false;
  }
  for(const [e,w] of awin.entries())if(!adaptive(W,w,e,0n)||adaptive(W,w-1,e,0n))throw Error("adaptive");
  function fixed(d,upper) {
    let best=upper;const seen=new Set;
    function R(S,F,k){
      if(k>=best)return;
      let rem=[];
      for(const x of D){
        const need=d-pop(x&S);if(need<=0)continue;
        const v=x&~(S|F),a=pop(v);
        if(a<need)return;
        if(a===need){R(S|v,F,k+a);return;}
        rem.push([v,need,a]);
      }
      if(!rem.length){best=k;return;}
      rem.sort((a,b)=>(a[2]-a[1])-(b[2]-b[1])||a[2]-b[2]);
      let used=0n,lb=0;
      for(const [x,t] of rem)if(!(x&used)){used|=x;lb+=t;}
      if(k+lb>=best)return;
      const key=S+":"+F;if(seen.has(key))return;seen.add(key);
      const order=ts.filter(t=>rem[0][0]&t).map(t=>[t,rem.reduce((s,[v])=>s+ +(!!(v&t)),0)])
                    .sort((a,b)=>b[1]-a[1]);
      let ban=F;
      for(const [t] of order){R(S|t,ban,k+1);ban|=t;}
    }
    R(0n,0n,0);return best;
  }
  for(const [i,w] of fwin.entries())if(fixed(i+1,w+1)!==w)throw Error("fixed");
}
```
Answered adaptive probes are implicit in the support S, since they cannot split it again. B retains erased columns only. The fixed search marks selected and forbidden columns. A row with exactly as many available columns as its unmet demand forces them all. Otherwise every completion chooses at least one available column of any unmet row, and branching by its first chosen column partitions the completions. The disjoint-row lower bound sums demands only when their candidate column sets do not intersect.

A 26-query fixed mixed-fault panel at cap 31, as (prime,residue) pairs, is
```
[[3,1],[5,1],[5,4],[17,1],[17,2],[17,5],[17,6],[17,14],[17,15],[19,4],[19,10],[19,13],[19,14],[23,1],[23,6],[23,10],[23,21],[29,5],[29,13],[29,19],[29,23],[31,6],[31,7],[31,16],[31,23],[31,27]]
```

The [two-cube fault replay](https://github.com/eliottcassidy2000/math/blob/a850fb7831e7264d568718a11d140cd9da27f9f6/research/gilbreath-real-prime-cubes-residue-read-fault-budgets.md) gives the original decoder; [Erdős's three-cube clean readout](https://github.com/eliottcassidy2000/math/blob/b0afb622d8f4800a30595ecdcc5f7def001bb290/research/erdos-gilbreath-three-actual-prime-cubes-residue-read-budgets.md) agrees independently with the clean columns. The [exact-versus-noisy atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) motivates retaining identical columns as one observable. Substituting shallow differences gives a [different fault frontier](https://github.com/eliottcassidy2000/math/blob/ad7b55b3719a6e89a9f94f17aca105aafb66be09/research/cauchy-gilbreath-actual-prime-cube-shallow-mixed-faults.md) and is not implicit in these residue probes. This is only a promised-list calculation on actual blocks, not a decoder for arbitrary starts or a test of Gilbreath's leading wall.
