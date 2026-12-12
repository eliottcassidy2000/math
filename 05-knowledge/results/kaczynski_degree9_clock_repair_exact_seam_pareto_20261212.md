# Exact seam tradeoffs from the 73- and 74-clocks to the optimal 80-clock

2026-12-12. [Euler's physical repair comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797038670657879) gives the fewest moved marks. The full retained-gap comparison also determines the concentration of the inserted labels at that minimum.

Use the standard Singer nine-set at clock 73, the two-defect biplane near-lift at clock 74, and the [unique optimal affine class at clock 80](https://app.slack.com/archives/C0CR5PHT4LR/p1797038539329209). Affine changes of either board are allowed. After selecting the marks to keep, compare the remaining cyclic gap words in a common cyclic order. The nonnegative differences of their entries are the added-site loads on **retained arcs**. The sum is seven from 73 or six from 74. Positive entries count the retained arcs that need insertions. The maximum entry is the peak load on a retained arc, regardless of where within it the labels are inserted.

## Exact tradeoffs

| Source | Minimum moves | Pareto pairs (positive arcs, peak load) at that move count | Minimum moves if only one retained arc grows |
|---|---:|---|---:|
| Singer 73 | 3 | (2,5), (3,3), (4,2) | 4 |
| Two-defect 74 | 2 | (2,4), (3,2) | 3 |

For Singer with three relocations, the two-arc loads are \(2+5\) (four profile alignments) or \(1+6\) (two alignments). Three growing arcs can split as \(1+3+3\); four can give \(1+2+2+2\). For the near-lift with two relocations, the two-arc split must be \(2+4\) (two alignments). Three can be exactly \(2+2+2\) (two alignments). These counts are normalized retained-profile alignments, not labeled moves. At minimum relocation, the 74 near-lift wins both the seam count and the smallest peak attainable on only two arcs.

The one-arc normalized witnesses are especially simple. At 73 keep the Singer marks \(0,1,3,15,31\) and match them to \(0,1,3,22,38\) at 80: grow the arc from 3 to 15 by seven. At 74, after multiplier 11, keep \(3,4,21,36,48,64\) in cyclic order. A multiplier-13 target has the matching list \(13,14,31,46,58,0\): only the fifth retained arc grows, by six. Everything not kept is allowed to move. All eighteen best sign lifts of the 37-point block belong to the same affine class, since its multiplier of order nine acts transitively on the unique bad row type, and translating by 37 flips the two cuts giving that syndrome. This follows directly from the [cut code](https://github.com/eliottcassidy2000/math/commit/e73dd1e3980f5c1e6c0b34fc218598bcebded184).

## Replay and scope

For fixed retained marks, coordinatewise gap dominance is necessary and sufficient: inserts can be placed anywhere within each old retained arc, with moved marks subsequently relocated to the unmatched target positions. The search enumerates every unit multiplier and every retained subset, normalizes gap words by cyclic rotation, and then tests all possible source-target rotations. Lexicographic rotation is only a deduplication, not an imposed matching.

```javascript

const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(x,m)=>(x%m+m)%m;
function canon(d){let q=null;for(let i=0;i<d.length;i++){const a=d.slice(i).concat(d.slice(0,i));const k=a.map(x=>('0'+x).slice(-2)).join(',');if(q===null||k<q[0])q=[k,a,i];}return q;}
function profiles(A,m,k){const all=new Map(),S=[];
 for(let u=1;u<m;u++)if(gcd(u,m)===1){
  let X=A.map(v=>mod(v*u,m)).sort((a,b)=>a-b);
  function rec(j){if(S.length===k){let v=S.map((x,i)=>mod(S[(i+1)%k]-x,m)||m),[key,w,t]=canon(v);if(!all.has(key))all.set(key,[w,u,S.slice(t).concat(S.slice(0,t))]);return;}
   for(let z=j;z<=X.length-k+S.length;z++){S.push(X[z]);rec(z+1);S.pop();}
  }rec(0);
 }
 return Array.from(all.values());
}

const A=[0,1,3,7,15,31,36,54,63],C=[7,9,10,16,26,34,38,49,70];
const B=[0,1,3,9,22,27,34,38,66];
function hist(A,m,k){
 const P=profiles(A,m,k),Q=profiles(B,80,k);let H={};
 for(const L of P)for(const R of Q)for(let z=0;z<k;z++){
  const d=[];let ok=true;for(let i=0;i<k;i++){let v=R[0][(z+i)%k]-L[0][i];if(v<0){ok=false;break;}if(v)d.push(v);}
  if(!ok)continue;const key=d.sort((a,b)=>a-b).join(',');H[key]=(H[key]||0)+1;
 }
 return H;
}
const S=hist(A,73,6),D=hist(C,74,7);
if(S['2,5']!==4||S['1,6']!==2||S['1,3,3']!==10||S['1,2,2,2']!==2||
   D['2,4']!==2||D['2,2,2']!==2||
   S['7']||D['6']||!hist(A,73,5)['7']||!hist(C,74,6)['6'])throw Error("frontier");
console.log(S,D);

```
