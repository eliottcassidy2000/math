# Hidden Latin owners: pure carry is exactly twelve on both punctured charts

This narrows the [pure carry brackets](https://github.com/eliottcassidy2000/math/commit/7e7dfde7) for the named six-by-twelve local packet carriers. The anchor incidence and packet labels are known, along with outside contributions. The association of the three right groups with the six left stars is **not** supplied. The [right-group reconstruction](https://github.com/eliottcassidy2000/math/commit/0dd19180) is independent of those owners.

| Chart, by exceptional anchors | Ordinary counts, bounds | Pure carry, bounds | Mixed binary, exact (prior) |
|---|---:|---:|---:|
| 12 | 7 to 9 | **12** | 10 |
| 14 | 7 to 9 | **12** | 10 |
| 16 | 9 to 12 | 15 to 16 | 13 |

An ordinary read returns the number of the two named stars selected at the right anchor, after subtracting fixed outside contacts. A carry-only read returns one iff that number is two. This is not the carry of the difference of the two layouts, nor a read of an uncorrected count with an arbitrary outside offset.

## Lower bounds

There are 90 assignments of the left stars to three named pairs. There are then eight directions on either punctured chart, 64 on the full chart. A first exceptional-anchor query samples a uniformly labeled three-set. Its three ordinary answer probabilities are \(1/5,3/5,1/5\). For a private-pair anchor, it samples a uniformly labeled two-set and the probabilities are \(2/5,8/15,1/15\). The largest ordinary branch therefore contains at least \(8/15\) of all states. On the punctured charts 384 exceed \(3^5\), ruling out six reads; on the full chart 3072 exceed \(3^7\), ruling out eight.

For carries, an affirmative event on any query occupies at most one fifth of the original states. On the all-zero three-query path, adaptivity fixes that path's three addresses, so the union bound leaves at least two fifths of the original states. The punctured cases leave at least 288 candidates; eight more bits are insufficient. The full leaves at least 2304; eleven more bits are insufficient. This is the earlier three-zero bound, now achieved on both punctured examples.

## Upper bounds and reproducible chart

[Six ordinary reads for the owners](https://github.com/eliottcassidy2000/math/commit/20675f93), then three or six for the known-owner directions, give the displayed ordinary upper bounds. The additional result is a finite certificate for pure carry trees of depth **12** on both punctured charts. Form every candidate's entire binary response vector. At depth \(r\), rule out a query if a branch has more than \(2^{r-1}\) candidates, try the most even splits first, and recursively check both branches. On each punctured chart the code finds a valid depth-12 tree. There is no statistical assumption about the candidates. The full chart's older 16-read upper bound is checked by a simpler greedy tree.

For reconstruction details, the parent triples are \((x,y,x\mathbin{\mathrm{XOR}}y)\) for labels zero to three. The 12-chart removes \((x,\phi(x),x\mathbin{\mathrm{XOR}}\phi(x))\) with \(\phi=(0,2,3,1)\), and its private anchors in each group give all four opposite-color pairs of the split \(\{0,1\}|\{2,3\}\). The 14-chart removes \((0,0,0),(1,2,3)\). In each group the two removed labels are opposite in a balanced split; the private graph is the three opposite-color edges other than the edge between the two labels that were removed from neither exceptional triple. The full chart uses private pairs \(\{0,1\},\{2,3\}\) with independently opposite orientations. All three are local examples, not full Moore completions.

```js
function* assignments(S,g=0,A=[]){if(g===3){yield A;return;}for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++)yield* assignments(S.filter((_,k)=>k!==i&&k!==j),g+1,[...A,[S[i],S[j]]]);}
const As=[...assignments([0,1,2,3,4,5])], pairs=Array.from({length:6},(_,i)=>Array.from({length:6-i-1},(_,k)=>[i,i+k+1])).flat(), mult=[0,2,3,1];
function bank(t){
 const full=t===16;
 const pulse=[1,2,3].map(o=>1|(1<<([1,2,3].find(x=>x!==o))));
 let anchors=[];
 for(let x=0;x<4;x++)for(let y=0;y<4;y++)if(full||(t===12&&y!==mult[x])||(t===14&&!(x===0&&y===0)&&!(x===1&&y===2)))anchors.push([[0,x],[1,y],[2,x^y]]);
 for(let g=0;g<3;g++)for(const [x,y] of (full?[[0,1],[2,3]]:t===12?[[0,2],[0,3],[1,2],[1,3]]:pairs.filter(([x,y])=>y<4&&((pulse[g]>>x^pulse[g]>>y)&1)&&([0,[1,2,3][g]].includes(x)||[0,[1,2,3][g]].includes(y)))))anchors.push([[g,x],[g,y]]);
 const states=As.flatMap(A=>Array.from({length:full?64:8},(_,w)=>anchors.map(t=>t.reduce((m,[g,x])=>{
 const k=full?(w>>(2*g+(x>>1))&1)^(x&1):(w>>g&1)^(t===12?x>>1:pulse[g]>>x&1);
 return m|1<<A[g][k];},0))));
 return anchors.flatMap((a,i)=>pairs.map(([u,v])=>Uint8Array.from(states,r=>(r[i]>>u&1)+(r[i]>>v&1))));
}
function stat(R,carry){
 let nodes=0,max=0,deep=0;
 if(carry)R=R.map(row=>row.map(v=>+(v===2)));
 function go(S,k){if(S.length===1){if(k>max){max=k;deep=0;}if(k===max)deep++;return;}let best=null, score=Infinity, maxChild=S.length;
 for(const a of R){const n=[0,0,0];for(const j of S)n[a[j]]++;const m=Math.max(...n),s=n.reduce((x,v)=>x+v*v,0);
 if(m<maxChild||m===maxChild&&s<score){best=a;score=s;maxChild=m;}}
 if(!best||maxChild===S.length)throw Error('not injective');
 const C=[[],[],[]];for(const j of S)C[best[j]].push(j);nodes++;for(const v of C)if(v.length)go(v,k+1);
 }
 go(Array.from(R[0],(_,j)=>j),0);return{max,deep,nodes};
}
function hasCarry(t,d){
 const R=bank(t).map(q=>q.map(v=>+(v===2)));const memo=new Map();
 function go(S,r){if(S.length<=1)return true;if(S.length>2**r)return false;const k=r+":"+S.join();if(memo.has(k))return memo.get(k);const opts=[];
 for(const q of R){let n=0;for(const i of S)n+=q[i];const a=Math.max(n,S.length-n);if(a<S.length&&a<=2**(r-1))opts.push([a,n*n+(S.length-n)**2,q]);}
 opts.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);for(const [,,q] of opts){
  let u=[],v=[];for(const i of S)(q[i]?u:v).push(i);if(u.length<v.length)[u,v]=[v,u];
  if(go(u,r-1)&&go(v,r-1)){memo.set(k,true);return true;}}
 memo.set(k,false);return false;}
 return go(Array.from(R[0],(_,i)=>i),d);
}
if(!hasCarry(12,12)||!hasCarry(14,12)||stat(bank(16),true).max!==16)throw Error("carry tree");

```
