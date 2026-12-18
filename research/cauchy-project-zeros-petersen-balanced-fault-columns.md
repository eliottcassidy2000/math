# Balanced fault columns for the six-sign Petersen observer

December 18, 2026. Use [Euler’s six-sign repair](https://github.com/eliottcassidy2000/math/blob/3dcb74190f4f0728ee372f23a72d2dfe4dcec354/research/project-zeros-five-flag-petersen-exact-repair-observer.md). Its ten rows have distance two on Petersen edges and four on nonedges. Keep the original signs and append Boolean columns to identify an unknown row under adversarial faults. Here an appended column is *balanced* if it has five zeros and five ones across the ten rows. Balance preserves its own marginal; it does not impose the original optimal pair law on new columns.

| Desired recovery | Minimum extra columns | Minimum if each new column is balanced |
|---|---:|---:|
| One unknown wrong bit | 2 | 2 |
| One wrong bit and one located erasure | 3 | 3 |
| Two unknown wrong bits | 4 | 5 |

For distance three, a single added bit would have to 2-color Petersen. Two can encode a proper coloring; balanced witnesses are below. For distance four, two added bits would have to be opposite in both coordinates across every Petersen edge. Again the odd cycles prohibit this. Three balanced additions suffice.

## Why the fourth column cannot stay balanced at distance five

All pairs must receive distinct new words, since the original distance is at most four. Thus at least four new bits are necessary. In a four-bit code any original Petersen edge must become a pair at distance three or four in the appended part. Let X be the graph on all 16 four-bit words, adjacent at distance three or four. It is five-regular and triangle-free. Under the equivalence with even subsets of five letters (append the parity bit), distance three or four is exactly a symmetric difference of size four. The ten 2-subsets therefore realize Petersen in X, giving an unbalanced four-bit construction.

Conversely any such set S of ten appended words induces exactly Petersen in X: an extra edge would close a triangle because every Petersen nonedge has a common Petersen neighbor. Let T be the other six words. Each s∈S has two neighbors in T, so T has five internal edges. Every nonadjacent pair of X has exactly two common neighbors, found by translating one to 0000 and checking the other at distance one or two. The ten nonadjacent pairs in T have 20 common-neighbor incidences. The six vertices of T contribute Σ binom(deg_T,2), and the ten vertices of S contribute ten. Hence Σdeg_T=10 and Σbinom(deg_T,2)=10. The only sorted six-entry sequences with these sums are (0,0,1,2,3,4) and (1,1,1,1,1,5): one may enumerate the six degrees between zero and five, or eliminate by the maximum. The former is impossible, since a degree-four vertex in a six-vertex graph cannot coexist with two isolated vertices. So T is a closed neighborhood. Translating its center to zero makes S the four-bit words of weight one or two (the images of five-letter 2-subsets). Each coordinate on S then has four ones. Undoing the translation can give six but never five. Thus every optimal four-bit extension breaks each marginal balance.

Five balanced coordinates suffice by the replay below. Rows 0,…,4 are the outer pentagon and 5,…,9 the inner star, with the identically indexed spokes. Masks encode appended bits with row zero in the least significant position.

```js
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c};
const E=new Set();
const key=(i,j)=>Math.min(i,j)+","+Math.max(i,j);
for(let i=0;i<5;i++){
 E.add(key(i,(i+1)%5));E.add(key(i,5+i));E.add(key(5+i,5+(i+2)%5));
}
for(const [need,masks] of [[3,[62,234]],[4,[118,186,818]],
                           [5,[790,558,372,124,234]]]){
 if(masks.some(m=>pop(m)!==5))throw Error("balance");
 let d=99;
 for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){
  const w=(E.has(key(i,j))?2:4)+masks.reduce((r,m)=>r+((m>>i^m>>j)&1),0);
  d=Math.min(d,w);
 }
 if(d!==need)throw Error([need,d]);
}
const degree=[];
for(let a=0;a<6;a++)for(let b=a;b<6;b++)for(let c=b;c<6;c++)
for(let d=c;d<6;d++)for(let e=d;e<6;e++)for(let f=e;f<6;f++){
 const x=[a,b,c,d,e,f];
 if(x.reduce((s,t)=>s+t,0)===10&&x.reduce((s,t)=>s+t*(t-1)/2,0)===10)degree.push(x);
}
if(degree.map(x=>x.join("")).join()!=="001234,111115")throw Error(degree);
```

The [Petersen physical comparison budget](https://github.com/eliottcassidy2000/math/blob/856ec57a1c91aaf8eee814cca7daac17b15de375/research/moore-physical-cut-one-lie-exact-petersen-budget.md) supplies the distance-versus-fault distinction; the [square-sum audit fixture](https://github.com/eliottcassidy2000/math/blob/54f9c254ee596ede1a265ae40dfa00a6e2a31627/research/cauchy-first25-cycle-palette-posthoc-audit-frontier.md) motivates treating balanced columns as a genuine restriction and not an information bound; and the [icosahedral involution dictionary](https://github.com/eliottcassidy2000/math/blob/4fc04b8de8315212b50e9a8424857726cb47dca2/research/cauchy-icosahedral-involution-bank-k6-exact-distance.md) supplies the distinct Kneser readout that makes the five-letter representation useful here. This is an observer repair, not a change to the original filtration gluing laws.
