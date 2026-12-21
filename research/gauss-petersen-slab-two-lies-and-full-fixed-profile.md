# Petersen slab edge queries: two lies, and the entire fixed-bank curve

This extends [Littlewood's one-lie physical-edge model](littlewood-petersen-slab-hidden-coordinate-one-lie.md). Each query names an unordered pair among six coordinates, and three different physical edges realize that question. No physical edge can be read twice. The signed model includes the unknown simultaneous complement of every answer; it is not Shannon's model of queries on the nine relative gauge coordinates.

For **two errors**, the unsigned budget is **11 fixed or 9 adaptive**, and the signed budget is **13 fixed or 10 adaptive**. The complete fixed budgets by tolerated number of errors are

    errors:     0  1  2  3  4  5  6  7  8  9 10 11
    unsigned:   4  7 11 14 19 22 26 29 34 37 41 44
    signed:     5  9 13 15 21 25 29 33 38 43 45  ∞

## Two-error lower bounds without a search

For a fixed q-read bank with degree d_i and copy count m_ij, distance D_ij=d_i+d_j−2m_ij. Each edge contributes to eight gauge-pair distances, so their total is 8q. A row of these distances sums to 2d_i+2q.

- Unsigned q=10: if d_i is 0 or 1, degree sum already exceeds 20. If d_i=2, a doubled incident edge forces its other endpoint to have degree at least 7, or two separate incident edges force two neighbors of degree at least 5; all other vertices need degree ≥3. Both force degree sum ≥21. Thus all degrees are ≥3. With total 20, at least four have degree 3 and they cannot be adjacent to each other; the remaining vertices cannot absorb all their incidences.
- Signed q=12: every pair distance must be 5,6,7, and same degree parity forces 6. Since degrees sum to 24 the odd parity group has even size. The excess over fifteen sixes is 6; hence the groups must have sizes two and four and their eight cross distances must be seven 7s and one 5. The two names on the small side then have row sums 34 and 32, so degrees 5 and 4. That contradicts their shared parity. Adding unused reads preserves a valid code, so each excluded budget also excludes all smaller ones.
- Unsigned adaptive depth 8: the first no branch has four candidates that spent no error and two that spent one. These require 4(1+7+21)+2(1+7)=132 distinct continuations in seven bits, more than 128. These transcript counts hold even adaptively, by prescribing error positions and padding early leaves. Signed depth 9 fails already at the root: 12(1+9+36)>512.

Fixed and adaptive witnesses, and an exact replay, follow. This is a marked finite read model; no claim on prime gaps or unmarked gauge identification follows.

## Replay

The fixed solver enumerates nondecreasing degree sequences, then fills the unique multiplicity intervals determined by the distance inequalities. Sorting is legitimate because all six names are initially symmetric. For signed, upper distance q−D is required in addition to the lower bound D. A capacity prune only rejects an endpoint whose remaining degree exceeds the remaining edges' total possible incidence. The two adaptive trees encode leaves as singleton bitmasks and nodes as [edge index, no subtree, yes subtree]. Use the same lexicographic edge order in both parts.

```js
const assert=x=>{if(!x)throw Error("certificate failed")};
const E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
function feasible(q,D,signed){
  const h=signed?q-D:Infinity;
  if(h<D||8*q<15*D||8*q>15*h)return false;
  const d=Array(6).fill(0);
  function pack(){
    const lo=E.map(([i,j])=>Math.max(0,Math.ceil((d[i]+d[j]-h)/2)));
    const hi=E.map(([i,j])=>Math.min(3,Math.floor((d[i]+d[j]-D)/2)));
    if(hi.some((v,k)=>v<lo[k]))return false;
    const r=d.slice();
    E.forEach(([i,j],k)=>{r[i]-=lo[k];r[j]-=lo[k]});
    function go(k){
      const cap=Array(6).fill(0);
      for(let u=k;u<15;u++){
        const [i,j]=E[u],v=hi[u]-lo[u];
        cap[i]+=Math.min(v,r[j]);cap[j]+=Math.min(v,r[i]);
      }
      if(r.some((v,i)=>v<0||v>cap[i]))return false;
      if(k===15)return true;
      const [i,j]=E[k];
      for(let v=Math.min(hi[k]-lo[k],r[i],r[j]);v>=0;v--){
        r[i]-=v;r[j]-=v;if(go(k+1))return true;r[i]+=v;r[j]+=v;
      }
      return false;
    }
    return go(0);
  }
  function deg(k,a,s){
    if(k===6)return s===0&&pack();
    for(let v=a;v<=Math.min(15,Math.floor(s/(6-k)));v++){
      if(s-v>15*(5-k)||k&&d[0]+v<D)continue;
      d[k]=v;if(deg(k+1,v,s-v))return true;
    }
    return false;
  }
  return deg(0,0,2*q);
}
const opt=[[4,5],[7,9],[11,13],[14,15],[19,21],[22,25],[26,29],[29,33],[34,38],[37,43],[41,45],[44,null]];
for(let e=0;e<opt.length;e++)for(let s=0;s<2;s++){
  const q=opt[e][s],D=2*e+1;
  if(q===null)assert(!feasible(45,D,s));
  else assert(feasible(q,D,s)&&!feasible(q-1,D,s));
}
const trees=[[0,[9,[14,[0,[9,[3,[8,[9,[3,32,16],[1,8,4]],[0,32,[4,2,32]]],[4,16,[0,[3,32,16],1]]],[10,[2,[1,[2,32,8],4],8],[1,[1,[2,16,8],4],4]]],[1,[0,[6,[3,32,16],[2,2,8]],[1,2,[1,2,1]]],[2,[0,4,[1,2,1]],1]]],[3,[4,[7,[4,[9,[3,32,16],[1,8,4]],32],[3,[0,[3,32,16],2],16]],[3,32,[3,32,[4,16,32]]]],[4,[3,[3,[4,16,32],16],16],[3,[3,32,[4,16,32]],[4,16,[0,[3,32,16],1]]]]]],[10,[2,[9,[4,[5,[2,[3,32,16],8],[0,4,2]],32],[1,[2,[1,[2,32,8],4],8],[1,[1,8,4],4]]],[6,[6,[1,[2,32,8],[0,4,1]],8],8]],[1,[9,[3,[9,[3,32,16],[1,8,4]],16],[1,[2,[1,[2,16,8],4],8],[1,[2,4,8],4]]],[1,[1,[2,[3,4,16],8],4],4]]]],[0,[0,[9,[3,[4,[5,[2,[3,32,16],8],[1,2,4]],32],[4,16,[1,[3,32,16],1]]],[10,[2,[1,[2,32,8],4],8],[1,[1,[2,16,8],4],4]]],[1,[5,[2,[3,[4,2,32],16],[1,8,1]],2],[2,[1,2,[2,4,1]],1]]],[1,[5,[2,[5,[0,[3,32,16],[1,2,1]],2],[1,[0,8,[1,2,1]],1]],[1,2,[1,2,[2,2,1]]]],[2,[1,[1,2,[2,2,1]],[2,[0,4,[1,2,1]],1]],[1,[1,[2,2,1],1],1]]]]],[0,[1,[6,[3,[8,[9,[10,[4,[2,[3,32,16],8],32],[3,[1,[3,32,16],4],16]],[1,[6,[9,[3,32,16],[1,8,4]],[2,[2,64,8],8]],[2,4,[1,8,[2,4,128]]]]],[4,[5,[4,[6,[3,32,16],[2,64,8]],32],[6,[1,[4,64,32],4],[0,64,[0,64,2]]]],[4,[4,[5,32,64],32],32]]],[4,[3,[3,[5,[2,[4,16,32],8],[1,64,4]],16],[1,16,[1,16,[2,16,128]]]],[1,[7,[3,32,[1,[3,32,16],128]],[4,16,[0,[3,32,16],256]]],[2,[1,[3,32,16],[0,128,512]],[0,128,[0,128,1]]]]]],[2,[5,[6,[7,[4,[2,[3,32,16],8],32],[3,[3,[4,64,32],16],16]],[2,[5,[6,[3,32,16],[2,64,8]],[0,64,[0,64,2]]],[7,8,[0,[2,64,8],256]]]],[9,[10,[0,[0,[4,64,32],2],2],[9,[0,[3,64,16],2],64]],[14,[7,[1,[2,64,8],4],[0,64,[0,64,2]]],64]]],[7,[4,[2,[2,[5,8,64],8],8],[4,8,[0,[1,[2,32,8],128],[1,256,1024]]]],[0,[2,[5,[2,[3,64,16],8],64],[7,8,[0,[2,64,8],256]]],[3,[0,[2,64,8],[2,2,256]],[1,256,[1,256,2048]]]]]]],[2,[1,[5,[3,[4,[5,[2,[3,32,16],8],[1,64,4]],32],[4,16,[1,[3,32,16],128]]],[1,[6,[5,[3,32,16],[6,4,64]],[0,64,[0,64,2]]],[7,4,[0,[6,4,64],512]]]],[3,[4,[1,[6,4,[6,4,64]],4],[4,4,[0,[1,32,[2,4,128]],[2,512,1024]]]],[0,[4,[3,4,[1,16,[2,4,128]]],[2,[0,[2,4,128],512],128]],[2,[0,[3,4,512],512],[5,[0,128,1],[2,512,2048]]]]]],[0,[3,[1,[2,[5,[2,32,8],[1,64,4]],[1,8,[3,8,128]]],[4,[2,4,[1,8,[2,4,128]]],[3,[0,[2,4,128],1024],128]]],[4,[4,[1,[2,16,8],[0,[2,4,128],2048]],128],[0,128,[9,[9,1,128],128]]]],[5,[0,[10,[1,8,[9,1,128]],128],[6,[9,1,[9,1,128]],[5,[1,256,1],[3,1024,2048]]]],[3,[4,[0,4,[3,1024,2048]],1024],[4,2048,[5,[0,128,1],[2,512,[3,1024,2048]]]]]]]]],[1,[2,[0,[5,[3,[4,[5,[2,[3,32,16],8],[0,64,2]],32],[4,16,[0,[3,32,16],256]]],[0,[6,[5,[3,32,16],[1,64,4]],[9,[9,2,64],64]],[10,2,[1,[9,2,64],512]]]],[3,[4,[0,[9,2,[9,2,64]],2],[4,2,[1,[0,32,[2,2,256]],[2,512,1024]]]],[1,[4,[3,2,[0,16,[2,2,256]]],[2,[1,[2,2,256],512],256]],[2,[1,[3,2,512],512],[5,[1,256,1],[2,512,2048]]]]]],[1,[3,[0,[2,[5,[2,32,8],[0,64,2]],[0,8,[3,8,256]]],[4,[2,2,[0,8,[2,2,256]]],[3,[1,[2,2,256],1024],256]]],[4,[4,[0,[2,16,8],[1,[2,2,256],2048]],256],[1,256,[6,[6,1,256],256]]]],[5,[1,[7,[0,8,[6,1,256]],256],[6,[0,[0,128,1],1],[5,[6,1,256],[3,1024,2048]]]],[3,[4,[1,2,[3,1024,2048]],1024],[4,2048,[5,[1,256,1],[2,512,[3,1024,2048]]]]]]]],[6,[2,[7,[0,[3,[1,[1,32,4],4],[0,[2,4,128],[2,512,1]]],[2,[7,[0,4,[2,512,1]],512],[5,1,[2,512,[3,1024,1]]]]],[4,[4,[0,[1,16,4],[1,2,[2,512,2048]]],512],[2,512,[2,512,[5,1,512]]]]],[5,[9,[14,1,[7,[0,[0,128,1],1],[1,256,[2,512,1]]]],[10,[9,1,[0,128,[3,1024,1]]],[0,128,[0,128,[4,2048,1]]]]],[6,[2,[7,[0,4,[2,512,1]],512],[5,[0,[0,128,1],1],[6,[2,512,1],[3,1024,2048]]]],[7,[3,1024,[3,1024,[4,2048,1]]],[4,2048,[2,512,[3,1024,2048]]]]]]],[3,[4,[1,[2,[0,[0,64,2],2],[1,[0,8,2],[3,1024,2048]]],[7,[4,[0,4,[3,1024,2048]],1024],[3,[1,2,[3,1024,2048]],2048]]],[3,[1,[1,[2,2,1024],1024],1024],[3,1024,[5,[1,256,1],[2,512,[4,2048,1024]]]]]],[8,[4,[4,2048,[4,2048,[5,1,2048]]],[5,[6,[0,[0,128,1],1],[1,256,[4,2048,1]]],[4,2048,[6,[2,512,1],[3,1024,2048]]]]],[9,[1,[2,[1,[2,2,256],512],256],[6,[2,512,[2,512,1]],[9,[1,256,512],[3,1024,2048]]]],[10,[3,1024,[1,256,[3,1024,2048]]],[4,2048,[2,512,[3,1024,2048]]]]]]]]]]];
for(let s=0;s<2;s++){
  const q=9+s, N=s?12:6;
  const M=E.map(([i,j])=>{const x=1<<i|1<<j;return s?x|((63^x)<<6):x});
  const lies=[[]];
  for(let i=0;i<q;i++){lies.push([i]);for(let j=i+1;j<q;j++)lies.push([i,j]);}
  for(let i=0;i<N;i++)for(const L of lies){
    let T=trees[s],k=0;const c=Array(15).fill(0);
    while(Array.isArray(T)){
      const [u,a,b]=T;assert(k<q && ++c[u]<=3);
      T=(((M[u]>>i)&1)^+L.includes(k++))?b:a;
    }
    assert(T===(1<<i));
  }
}
```
