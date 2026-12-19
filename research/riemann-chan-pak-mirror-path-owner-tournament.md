# A tournament on half as many vertices governs mirror-fixed path parity

Let T be any tournament on 2m vertices with a fixed-point-free involutive anti-automorphism α. Pair the vertices under α. For two distinct pairs i and j, choose one member of each by a bit s_i or s_j, and ask whether the chosen member of i points to that of j. Simultaneous bit complement negates the answer, by the anti-automorphism. On two binary inputs, this condition leaves exactly the four functions s_i, 1−s_i, s_j, 1−s_j. So the arc reads exactly one of the two pair bits; call that pair its owner. Direct a tournament U on the m pairs from owner to nonowner.

A path fixed by α followed by reversal is a directed list of one representative per pair followed by its forced reflected half. Fix an order of the pairs. Each adjacent arc imposes a value of its owner bit, and the middle arc imposes the final pair's bit. Conflicting imposed values give zero mirror-fixed paths for that order. Otherwise the number is exactly 2^f, where f is the number of unqueried pair bits. In particular:

    mirror-fixed path count ≡ Hamiltonian path count of U (mod 2).

Indeed an order contributes oddly iff every bit was queried. There are m constraints including the final bit, so this happens iff all constraints have distinct owners. Starting from the final pair and working backward, each edge must be owned by its earlier endpoint: the later endpoint already owns the next edge or middle slot. Conversely such a directed order in U gives independent consistent constraints and exactly one fixed path.

This is a reduction for the mirror-fixed count, not for the full Chan–Pak count and not a realization theorem for prescribed path numbers. For [Euler's self-converse Paley pair](https://github.com/eliottcassidy2000/math/blob/13e7c819cbbae4cfce5ab1195125de79c885e67d/research/euler-chan-pak-two-orbit-self-converse-path-orbits.md), the 5040 orders of the seven mirror pairs split as follows:

    conflicting        3132
    0 free bits          67
    1 free bit          862
    2 free bits         878
    3 free bits         101

There are no others. Thus the reduced owner tournament has 67 Hamiltonian paths, and 67+2·862+4·878+8·101=6111 recovers the mirror-fixed count.

## Replay

```js
const m=7, Z=3, rep=(i,s)=>s?7+(7-i)%7:i;
function arc(i,j){
 if(i===j)return false;
 const a=+(i>=7), b=+(j>=7), d=(j%7-i%7+7)%7;
 if(a===b)return [1,2,4].includes(d);
 return a===0?!!(Z>>d&1):!(Z>>((7-d)%7)&1);
}
let hist=Array(m).fill(0), bad=0;
function solve(L){
 if(L.length<m){for(let j=0;j<m;j++)if(!L.includes(j))solve([...L,j]);return}
 const vals=Array(m).fill(-1);
 const assign=(x,s)=>{if(vals[x]>=0&&vals[x]!==s)return false;vals[x]=s;return true};
 const last=L[m-1];
 assign(last,arc(rep(last,0),rep(last,1))?0:1);
 for(let k=0;k<m-1;k++){
  const a=L[k], b=L[k+1], z=arc(rep(a,0),rep(b,0)), u=arc(rep(a,1),rep(b,0));
  if(!assign(z===u?b:a,z?0:1)){bad++;return}
 }
 hist[vals.filter(x=>x<0).length]++;
}
solve([]);
if(bad!==3132||String(hist)!=="67,862,878,101,0,0,0")throw Error("inventory");
```
