# Weighted ramp windows certify 539 tolerated misses at width 100,000

The [eight-phase wheel bound](https://github.com/eliottcassidy2000/math/blob/2c5e5b85a459232af807afda1871a307d729a8ba/research/gilbreath-seven-prime-wheel-eight-interior-phase-defect-bound.md) used a weight-one certificate in each disjoint window. Some windows instead force two or three missed labels. Keeping the costs *and* their full physical supports gives a weighted interval bound. At q=100000, if s is coprime to 15, all labels exceed 29, and at most **539** labels are composite, at least six of the seven scale primes still divide s. The least pair-specific certificate is now the wheel (17,29), not (23,29).

## Recurrence and packing

For each residue h of the starting time and each allowance j=0,1,2, retain the set A_j[v] of reachable labels at gap v with at most j nonunit labels so far. A_0 starts at the unit mask U, while A_1 and A_2 start at the full mask (an initial label costs at most one). From the previous time, rotate the union of the two possible gap predecessors by twice the new gap. Call this unfiltered bitset R_j. The new state is
```
A'_j = (R_j & U) | (R_(j−1) & complement(U)),  R_(−1)=0.
```
This charges every nonunit exactly once, including the first label. If the entire layer j vanishes after l moves, [h,h+l] forces j+1 misses. Its reflected window [P−h−l−2,P−h−2] forces the same number, with the same label-side shift as the earlier proof. Each interval has both endpoints included. At a fixed width, use weighted interval scheduling within each full period and within the final incomplete period. Disjoint intervals add; alternatives overlapping in even one label cannot add. Do this separately on each of the two physical ramps. Different omitted-prime pairs are never charged jointly.

## Certified numbers at q=100000

| Pair | Wheel P | Defect weight per full period per ramp | Defect weight in the remainder per ramp | Total across both ramps |
|---|---:|---:|---:|---:|
| 17,29 | 7395 | 20 | 10 | 540 |
| 17,23 | 5865 | 16 | 1 | 546 |
| 13,29 | 5655 | 16 | 11 | 566 |
| 19,29 | 8265 | 24 | 3 | 582 |
| 19,23 | 6555 | 20 | 6 | 612 |
| 23,29 | 10005 | 32 | 29 | 634 |

All other pairs certify more than 634 misses at this q. The schedule is a lower bound on the true minimum; its optimization concerns only the listed candidate intervals. The recurrence and scheduling work at any width, including composite q: in the preceding proof, the table of eight bare phases provides a reusable bank; the extra table below can be applied only where it improves the result.

## Replay

```js
const frontier=(ps,h0,cap,depth)=>{
const P=ps.reduce((a,b)=>a*b,1),N=BigInt(P),one=1n,mask=(one<<N)-one;let U=0n;
for(let t=P-1;t>=0;t--)U=(U<<one)|BigInt(+ps.every(p=>t%p));const non=mask^U;
const sh=Array.from({length:P},(_,v)=>BigInt(2*v%P)),rest=sh.map(x=>N-x);
let A=Array.from({length:depth+1},(_,j)=>Array(P).fill(j?mask:U)),G=Array.from({length:depth+1},()=>Array(P).fill(0n)),ends=Array(depth+1).fill(0);
for(let t=1;t<=cap;t++){
 const alive=Array(depth+1).fill(false),h=(h0+t)%P;
 for(let v=0;v<P;v++){let a=v+h,b=v-h;if(a>=P)a-=P;if(b<0)b+=P;let prev=0n;
  for(let j=0;j<=depth;j++){const z=A[j][a]|A[j][b],w=((z<<sh[v])|(z>>rest[v]))&mask;const q=(w&U)|(prev&non);G[j][v]=q;if(q)alive[j]=true;prev=w;}}
 for(let j=0;j<=depth;j++)if(!alive[j]&&!ends[j])ends[j]=t;
 if(ends[depth])break;[A,G]=[G,A];
}
return ends;
};
const pack=(rows,extra,q)=>{
return rows.map(([a,b,...L])=>{
 const P=15*a*b,W=[];
 function add(h,l,k){W.push([h,h+l,k],[P-h-l-2,P-h-2,k]);}
 for(let i=0;i<8;i++)add(Math.floor(i*P/8),L[i],1);
 for(const [x,y,h,...v] of extra)if(x===a&&y===b)for(let j=1;j<v.length;j++)if(v[j])add(h,v[j],j+1);
 const A=W.filter(([l,r])=>0<=l&&r<P).sort((x,y)=>x[1]-y[1]);
 const d=[[0,[]]];
 for(let i=0;i<A.length;i++){const w=A[i];let k=i;while(k&&A[k-1][1]>=w[0])k--;const t=d[k][0]+w[2];d.push(t>d[i][0]?[t,[...d[k][1],w]]:d[i]);}
 const [v,Wfull]=d.at(-1),rn=A.filter(w=>w[1]<q%P).length;
 return {a,b,P,v,rem:d[rn][0],force:2*(v*Math.floor(q/P)+d[rn][0]),Wfull};
}).sort((x,y)=>x.force-y.force)
};
const base=[[7,11,37,48,46,38,35,48,50,37],[7,13,37,37,61,48,35,38,61,48],[7,17,37,38,61,48,35,37,61,48],[7,19,37,48,61,38,35,48,61,37],[7,23,37,48,61,37,35,48,61,38],[7,29,37,37,61,48,35,38,61,48],[11,13,82,62,70,60,82,70,54,70],[11,17,86,77,90,72,83,62,54,60],[11,19,97,72,54,77,83,60,90,62],[11,23,97,60,54,62,83,72,90,77],[11,29,97,62,90,60,83,77,54,72],[13,17,90,151,112,117,102,78,112,88],[13,19,127,126,112,151,102,88,138,78],[13,23,144,88,112,78,102,126,138,162],[13,29,144,78,138,88,102,162,112,126],[17,19,184,173,179,144,226,204,144,163],[17,23,178,191,212,217,237,242,226,153],[17,29,202,303,282,279,300,213,224,304],[19,23,232,259,247,264,229,249,265,242],[19,29,288,280,338,306,317,295,318,280],[23,29,349,338,420,365,377,402,333,468]];
const extra=[[23,29,0,349,428,612],[23,29,1250,338,440,557],[23,29,2501,420,527,649],[23,29,3751,365,471,663],[19,29,0,288,417,516],[19,29,1033,280,332,474],[17,29,0,202,345,427],[19,23,0,232,288,384]];
for(const [a,b,h,...L] of extra){
 const x=frontier([3,5,a,b],h,L.at(-1),2);
 if(String(x)!==String(L))throw Error([a,b,h,x,L]);
}
const R=pack(base,extra,100000);
if(String(R.slice(0,6).map(x=>x.force))!=="540,546,566,582,612,634")throw Error("packing census");
```

Compare the [exact smaller-wheel min-plus law](https://github.com/eliottcassidy2000/each-problem/commit/51bcd1154778d9fd217353d80824ee73a62198d3) for a different kind of result that optimizes the entire sign word; the [central Pascal defects atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/e3dc8f0cd7bcb658b8d9898747f2333b6f0f113f) for keeping position and defect count together; and the [joint CRT tails atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/disjoint-prime-packets-conditional-crt-tail-density.md) for avoiding independent use of overlapping arithmetic sites. This does not give a prime occurrence.
