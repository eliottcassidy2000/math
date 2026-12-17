# Exactly 26 universal physical reads for two wrong counts on the 64-grid

In the [26-read near-bank with one ternary failure](https://github.com/eliottcassidy2000/math/blob/ff9b3bd1842162ac0cc2afc1dc92c171a35bb866/research/lonely-runner-64-grid-two-errors-26-integers-except-ternary.md), replace the **singleton [25] by the pair [11,19]**. Keep the other 25 physical probes unchanged. The resulting bank recovers the whole 16-coordinate phase state despite **two arbitrary wrong replies**, without rereads, over the integers and **every** modulus. It also survives any four flagged erasures. The all-moduli optimum is exactly **26**, by the [binary lower bound for the 27-read predecessor](https://github.com/eliottcassidy2000/math/blob/99474162d466e9ce3c970bef4ad0caba6e011231/research/lonely-runner-64-grid-two-error-universal-physical-reads.md) using [Simonis](https://doi.org/10.1109/TIT.1987.1057263). This lower bound uses the requirement at modulus 2; it does not establish the integer-only optimum.

## How the repair works

In the original ordered systematic chart, the proposed row has coordinates

```
0,0,−1,0,−1,2,0,−2,2,0,0,1,0,0,1,−1.
```

It reads 2 on the specific lost ternary state e_6−e_7, so it distinguishes that pair. Its coefficient in the removed basis position 4 is −1, so the new sixteen designated basis values are still a unimodular change of phase coordinates. The physical row was found by taking the intersection closure of the single-guard masks and using the original bank's 75 weight-five binary words: a replacement at a given position must hit each such word formerly hitting that position. A removed position inside the original four-erasure defect cannot work, since the adversary could erase the new row together with the other three bad positions. The only remaining single physical replacement passing that binary screen is the one above.

The ternary repair and binary screen alone are not a proof. The replay performs **all 14,950 four-row deletion checks** in the new unimodular basis. If k identity rows disappear, keep the other 16−k identity coordinates and project surviving extra rows to the k omitted coordinates. Their k-minors have gcd one in all 14,740 cases with k≥1; the other 210 cases retain the entire basis. The matrices are small enough that the replay's integer arithmetic is exact. An integer left inverse therefore remains for each erasure set; it also reduces to a left inverse over any modulus. Two candidate states explaining the same received word with at most two errors each agree on the complement of at most four positions and hence coincide. To decode, try ignoring two rows, solve the surviving equations using the certified left inverse, and verify agreement outside the ignored rows. These are literal named phase measurements, not arbitrary binary linear encodings.

The earlier [local exclusion around the 27-bank](https://github.com/eliottcassidy2000/math/blob/299d14a62ea28789bafe4e51f7bd594a79fd19fa/research/ramanujan-lonely-runner-64-grid-two-error-27-bank-local-rigidity.md) still holds: the successful bank starts from a different near-optimal physical state. This solves the finite noisy-read subproblem, not any unbounded Lonely Runner case.

## Exact replay

```js
const L=[[17,21,23],[17,21,31],[7,13,15],[3,17,21],[15,23,27],[7,9],[7,13,23],[21,27,31],[17,25,31],[5,21,25]];

const B=[[],[1,3,5],[5],[1,5],[11,19],[1,25],[61],[1,61],[3,5],[1,49],[53],[1,53],[9],[1,9],[45],[1,45]];
const row=g=>Array.from({length:16},(_,i)=>Number(g.every(u=>{const r=u*(2*i+1)%64;return r>16&&r<48;})));
const Q=B.map((b,i)=>[...row(b),...Array.from({length:16},(_,j)=>+(j===i))]);
for(let k=0;k<16;k++){
 let i=k;while(Math.abs(Q[i][k])!==1&&i<15)i++;if(Math.abs(Q[i][k])!==1)throw Error("pivot");
 [Q[k],Q[i]]=[Q[i],Q[k]];if(Q[k][k]<0)Q[k]=Q[k].map(x=>-x);
 for(let r=0;r<16;r++)if(r!==k&&Q[r][k]){const a=Q[r][k];Q[r]=Q[r].map((x,j)=>x-a*Q[k][j]);}
}
function phys(g){const r=row(g);return Array.from({length:16},(_,j)=>r.reduce((s,x,i)=>s+x*Q[i][16+j],0));}
function subsets(n,k,i=0){if(k===0)return [[]];return Array.from({length:Math.max(0,n-i-k+1)},(_,j)=>j+i).flatMap(v=>subsets(n,k-1,v+1).map(a=>[v,...a]));}
function det(a){if(!a.length)return 1;return a[0].reduce((s,x,j)=>s+(j%2?-1:1)*x*det(a.slice(1).map(r=>r.filter((_,i)=>i!==j))),0);}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function check(extra,cap=Infinity) {
 const E=extra.map(phys),n=E.length;let fails=[],tests=0;
 for(let k=1;k<=4;k++){
  const S=subsets(n,k),U=subsets(n,4-k);
  for(const I of subsets(16,k)){
   const Z=S.map(J=>det(J.map(j=>I.map(i=>E[j][i]))));
   for(const drop of U){
    let g=0;
    for(let j=0;j<S.length&&g!==1;j++)if(Z[j]&&S[j].every(a=>!drop.includes(a)))g=gcd(g,Z[j]);
    tests++;if(g!==1){fails.push({I,drop,g});if(fails.length>=cap)return {tests,fails};}
   }
  }
 }return {tests,fails};
}

if(new Set([...B,...L].map(g=>row(g).join(""))).size!==26)throw Error("duplicate");
const high=Math.max(...L.flatMap(g=>phys(g).map(Math.abs)));
if(24*high**4>=Number.MAX_SAFE_INTEGER)throw Error("precision");
const result=check(L);if(result.tests!==14740||result.fails.length)throw Error(JSON.stringify(result));
```
