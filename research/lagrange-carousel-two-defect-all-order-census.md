# Exact all-order two-defect rooted carousel repair profiles

Use the [optimal clean-cut decomposition](https://github.com/eliottcassidy2000/math/commit/1f8352225afba7bf0f7391d713c6c4c495128903) and the [strict swap sharpening](https://github.com/eliottcassidy2000/each-problem/commit/1aee3db69d7d9545fd9e517c4fd898cba948c351). At C=2 the following finite census exhausts all orders, including the number of nearest labeled root-preserving targets for each chart.

A strong tournament on s sites has at least s-2 directed triangles, as in the [strong odd-cycle census](https://github.com/eliottcassidy2000/each-problem/commit/64d706fca570b1fe098e70191aafeb31aecaa866). Thus the only nontrivial shore components can be a single strong four-site component (two triangles) or two directed triangles. If the two triangle intervals are disjoint on the paired index line, the clean cut separates them. The [one-defect theorem](https://github.com/eliottcassidy2000/each-problem/commit/967cb8391ab5a65723194a05308a388ede7a0268) gives cost 6 with 4 labeled nearest targets. Otherwise the triangles are on opposite shores and overlap. Relative offset d is the first I index minus the first O index, so it lies between -2 and 2. The strong four-site case is fixed up to isomorphism: reverse the board and rescore if that component is in I rather than O. A directed triangle's cyclic labeling may be fixed, since its vertices tie. A strong four-tournament is unique up to isomorphism; the canonical score-sorted representative used here is the matrix printed by the replay.

For each template, put B_ij=1 if O_i beats I_j. The row sums must be m minus the internal O scores, and column sums must be 1 plus the internal I scores. Conversely these margins ensure full rooted regularity. List all fillings (at most 10 per template) and test all pairs of local shore permutations. Each target has a uniquely determined order on its two transitive shores, so the minimizer multiplicities are counts of distinct labeled targets. Outside the window all optimal targets respect the clean cuts. These are labeled fillings for fixed internal shore orientations, not isomorphism counts.

| Window | Number of fillings at each (distance, number of labeled minimizers) |
|---|---|
| one strong four-site component | (3,1):3; (4,1):2; (4,2):2; (5,3):1 |
| opposite shores, d=-2 | (6,4):9 |
| opposite shores, d=-1 | (4,1):9; (6,9):1 |
| opposite shores, d=0 | (4,3):3; (5,6):3 |
| opposite shores, d=1 | (4,3):3; (5,6):3 |
| opposite shores, d=2 | (4,1):9; (6,9):1 |

The two-defect distance can therefore be 3,4,5,6. The joined windows can have nine nearest labeled targets: coupling is visible even when the distance is the same six as two independent components. The optimum here keeps the root and all its incident arcs.

## Exact replay
```js
const census = (() => {
const perm=l=>l.length?l.flatMap((x,i)=>perm(l.filter((_,j)=>j!==i)).map(w=>[x,...w])):[[]];
const B=m=>Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(i<j)));
const rev=(A,i,j)=>{A[i][j]^=1;A[j][i]^=1};
let board4=null;for(let q=0;q<64;q++){const A=B(4);let k=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(q>>k++&1)rev(A,i,j);if(A.map(row=>row.reduce((a,b)=>a+b,0)).join("")==="2211"){board4=A;break}}
function run(kind,d){
const m=kind==="four"?4:3+Math.abs(d), O=kind==="four"?board4:B(m),I=B(m); if(kind!=="four"){let a=Math.max(0,-d),b=Math.max(0,d);rev(O,a,a+2);rev(I,b,b+2)}
const rows=O.map(r=>m-r.reduce((a,b)=>a+b,0)),cols=I.map(r=>1+r.reduce((a,b)=>a+b,0));
const P=perm(Array.from({length:m},(_,i)=>i));
function sh(A,p){let W=0;for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)W+=1-A[p[i]][p[j]];return W}
const U=P.map(p=>[p,sh(O,p)]),V=P.map(p=>[p,sh(I,p)]);
const counts={}, sample={}; function solve(W){let best=1e9,num=0;for(let [p,a] of U)for(let [q,b] of V){let x=a+b;if(x>best)continue;for(let i=0;i<m;i++)for(let j=0;j<m;j++)x+=W[p[i]][q[j]]!==+(j<=i);if(x<best){best=x;num=1}else if(x===best)num++}const k=best+","+num;counts[k]=(counts[k]??0)+1;sample[k]??=W.map(r=>r.join(""))}
function rec(i,rem,W){if(i===m){if(rem.every(x=>x===0))solve(W);return}for(let z=0;z<1<<m;z++){const a=rem.map((_,j)=>z>>j&1);if(a.reduce((x,y)=>x+y,0)!==rows[i])continue;const b=rem.map((r,j)=>r-a[j]);if(b.some(x=>x<0||x>m-i-1))continue;rec(i+1,b,[...W,a])}}rec(0,cols,[]);return {kind,d,m,O:O.map(x=>x.join("")),counts,sample};}
return [run("four",0),...[-2,-1,0,1,2].map(d=>run("opp",d))];
})();
console.log(JSON.stringify(census));
```
