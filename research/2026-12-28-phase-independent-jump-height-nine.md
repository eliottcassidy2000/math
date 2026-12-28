# Phase-independent jump-polynomial obstruction for the four-filter prefix

For the four-stage half-circle prefix J=(1+E^10-E^11)(1+E^31-E^34)(1+E^3-E^9)(1+E^9-E^19), no irrational rotation phase allows a fifth integer filter P of coefficient mass <=11 with P(1)=1 and |P(2187/2048)|<1. This strengthens the [fixed marked phase mass-seven exclusion](https://github.com/eliottcassidy2000/math/commit/c402ed09ae3d64b93d9912db566a4fff1ea2ce58) and [signed feasibility strip](https://github.com/eliottcassidy2000/math/commit/b092a63502eb4cfc276cd6ba1492c04e6d491ae4). It is phase-independent and does not require constructing phase chambers.

For irrational beta, all sites j beta (mod1) are distinct, and none equals 1/2+k beta. The jump of the filtered half-circle tape at j beta is [E^j]JP, and the opposite boundary orbit has the negative of that coefficient. If the filtered tape is binary, each individual jump is -1,0,1. This is necessary, not sufficient (jump signs must alternate in circular order). In particular the coefficient height of JP is at most1. All normalized filters with P(1)=1 and coefficient mass L are considered by descending signed-term placements, (L+1)/2 positive, (L-1)/2 negative. Strip common monomial. The arithmetic branch inequality |q| M^(h-k)<(r+1)D^h is proved in the preceding paper. Reindex J by reversed degree, so adding a term at offset h can change only indices >=h in the partial convolution. Once a coefficient with magnitude >1 has appeared at index s, the next offset cannot exceed s: it would leave that coefficient forever unrepairable. At a leaf inspect all remaining coefficients, retaining only |P(R)|<1. The finite branch is exact; the cap=512 is never hit.

Exact results: mass3 node counts 2,49,168, reject 92 contracting leaves by jump height, zero survivors, largest attempted offset26; mass5 2,98,577,1691,2449, reject1410, max37, zero survivors; mass7 2,118,908,3783,11163,20992,21684, reject11507, max57, zero survivors; mass9 2,134,1130,5426,19409,53720,111019,162319,139907, reject71510, max64, zero survivors. Mass1 is a monomial, which cannot contract. Mass11 node counts 2,146,1316,6806,26210,82496,216280,460194,768326,956822,737977, reject373105 contracting leaves, max73, zero survivors. Thus a fifth filter needs mass >=13 for **every irrational phase** with this precise prefix.

This also explains a subtle error in using a rational phase sample at an endpoint order wall. E.g. the rational beta=11/205 can alias opposite signed boundary jumps and makes the seven-term polynomial E^222-E^216-E^205+E^126-E^17+E^11+1 appear legal on its coarse rational cells (evaluated magnitude approximately .090817760048). Its cumulative product has coefficient height >1, so it cannot be legal at any irrational beta. Exact infinitesimal sweeps at 11/205 on either side have occupancy ranges [-3,4] and [-2,3]. A phase chamber enumeration must include walls of reduced odd denominator as well as even denominators. The jump prune avoids this alias rather than treating rational coincidences as legitimate irrational lifts.

## Replay
```js
function universalJump(pos,neg,filters,cap=512){
 const M=2187n,D=2048n,mp=[1n],dp=[1n];for(let j=1;j<=cap;j++){mp.push(mp[j-1]*M);dp.push(dp[j-1]*D)}
 const J=filters.reduce((a,f)=>{let z=new Map;for(let [i,c] of a)for(let [j,d]of f)z.set(i+j,(z.get(i+j)||0)+c*d);return [...z].filter(x=>x[1])},[[0,1]]);const H=Math.max(...J.map(z=>z[0])),rev=J.map(([i,c])=>[H-i,c]);const A=new Int8Array(cap+H+1);
 let visits=Array(pos+neg).fill(0),prunes=Array(pos+neg).fill(0),capHits=0,maxJ=0,maxSpan=0,found=[],cnt=0;
 const add=(k,s)=>{for(let [i,c]of rev)A[k+i]+=s*c};
 function fn(st,q,k,p,n){
 let r=p+n;visits[st.length-1]++;if(!r){if(q<=-dp[k]||q>=dp[k])return;for(let j=k;j<=k+H;j++)if(Math.abs(A[j])>1){prunes[st.length-1]++;return}cnt++;maxSpan=Math.max(maxSpan,k);found.push(st.map(([j,s])=>[k-j,s]));return}
 let lim=cap;for(let j=k;j<=k+H;j++)if(Math.abs(A[j])>1){lim=Math.min(lim,j);break}
 for(let j=k;j<=lim;j++){let partial=q*mp[j-k];if((partial<0n?-partial:partial)>=BigInt(r+1)*dp[j])break;maxJ=Math.max(maxJ,j);if(j===cap)capHits++;let last=st.at(-1)[1];if(p&&(j!==k||last===1)){add(j,1);fn(st.concat([[j,1]]),partial+dp[j],j,p-1,n);add(j,-1)}if(n&&(j!==k||last===-1)){add(j,-1);fn(st.concat([[j,-1]]),partial-dp[j],j,p,n-1);add(j,1)}}
 }
 add(0,1);fn([[0,1]],1n,0,pos-1,neg);add(0,-1);add(0,-1);fn([[0,-1]],-1n,0,pos,neg-1);add(0,1);
 return {cap,visits,prunes,capHits,maxJ,maxSpan,cnt,found}
}
let B=[[[0,1],[10,1],[11,-1]],[[0,1],[31,1],[34,-1]],[[0,1],[3,1],[9,-1]],[[0,1],[9,1],[19,-1]]];
for(let m of [3,5,7,9,11])console.log(m,universalJump((m+1)/2,(m-1)/2,B));
```

The archive link to [July fixed signed-provider fibres and loss of continuous component geometry](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L8828-L8862) is literal at the level of keeping signed constraints; the phase-independent jump ledger plays the role of the preserved local predicate and does not identify geometry. The [exact normalized ternary replay](https://github.com/eliottcassidy2000/each-problem/commit/6181b813a694d947b8f528b7ac05ff3a062fb13e) is the special case from which the algebraic gap search grew. The result says nothing about a physical integer orbit or a different four-step prefix.
