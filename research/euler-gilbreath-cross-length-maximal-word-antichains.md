# The two cap-nine carriers have very different truncation antichains

In the [24-length comparison](https://github.com/eliottcassidy2000/math/blob/da6f01067cd65e8d01c83e5ade64f413067245d2/research/euler-gilbreath-cross-length-carriers-two-reversals.md), both minimum carrier families have nearly identical long-word counts. There is an exact structural distinction: **each 30-site carrier has ten maximal words; the 32-site carriers have 35 or 36** in the tested catalogues. A maximal word means one not obtained by deleting end gaps of a longer supported word. The comparison uses marked shifted positions, so copies of an unmarked gap string can be different.

| Run length | Maximal words on each 30-site carrier | Maximal words on 32-site carriers |
|---:|---:|---:|
| 24 | 4 | 5 |
| 23 | 2 | 0 |
| 22 | 1 | 2 |
| 20, 18 | 0 | 1 each |
| 11, 10 | 0 | 2, 1 |
| 8, 7, 6, 5, 4 | 0 | 1, 4, 1, 1, 3 |
| 3 | 1 | 3 |
| 2 | 0 | 8 or 7 |
| 1 | 2 | 2 or 4 |

Unlisted lengths have zero maximal words in both families. A carrier with the 51-word length-two signature has eight maximal length-two words and two maximal length-one words. A carrier with 50 has seven maximal length-two words and four maximal length-one words. See the [uncapped extension](https://github.com/eliottcassidy2000/math/blob/62e80d3875322e285e11c8708691f66c1ed7fc14/research/gilbreath-cap-nine-carrier-exact-erosion-law.md). This is why tracking only the total 50/51 split misses where the extra short words enter.

## Exact compression and replay

For each carrier filter the compiled words at every length by containment of all shifted sites. The resulting poset is closed under deleting the first or last gap whenever the result still has at least one tested cell and does not cross the chosen representative boundary of the common progression coordinate. For these eight supports all retained ordinary start representatives lie in [0,2310), so each intermediate suffix start between two contained words is represented in the same coordinate. A word is therefore not maximal exactly when it is a one-step truncation of some supported word at the next length. Every supported word is a truncation of a maximal word, by extending until this finite process halts. Thus the list of maximal labeled words is a lossless generating register, not the list of their counts in the table.

After the [cross-length closure replay](https://github.com/eliottcassidy2000/math/blob/419f128a0baa363ea74db75acb0f02d8ab2edd52/research/gilbreath-cap-nine-cross-depth-closure-doublet.md), where b holds the minimum length-23 supports, append:

```js
const M=Array.from({length:24},(_,j)=>make(24-j).map(([w,s])=>{
 let N=2*s%1155;if(!(N%2))N+=1155;
 const P=[N];for(const g of w)P.push(P.at(-1)+2*Number(g));return P;
}));
for(const j of [8,7])for(const U of b.lead[j][3]){
 const A=M.map(L=>L.filter(P=>P.every(x=>U.includes(x))));
 const count=A.map((Z,i)=>{
   const sub=new Set(i?A[i-1].flatMap(P=>
     [P.slice(1).join(","),P.slice(0,-1).join(",")]):[]);
   return Z.filter(P=>!sub.has(P.join(","))).length;
 });
 const nz=Object.fromEntries(count.map((v,i)=>[24-i,v]).filter(z=>z[1]));
 if(j===8 && JSON.stringify(nz)!==JSON.stringify({1:2,3:1,22:1,23:2,24:4}))
   throw Error("30-site antichain");
 if(j===7){
   const a=A[22].length===51 ? [2,8,35] : [4,7,36];
   const want={1:a[0],2:a[1],3:3,4:3,5:1,6:1,7:4,8:1,10:1,11:2,18:1,20:1,22:2,24:5};
   if(JSON.stringify(nz)!==JSON.stringify(want)||
       count.reduce((s,v)=>s+v,0)!==a[2])throw Error("32-site antichain");
 }
}
```

This classifies maximal generators within lengths 1 through 24. It does not claim the words are witnessed by actual consecutive primes or exclude extensions at length 25 outside the stipulated catalogue.
