# Chained opposite-boundary certificate through prime 1,499,977

Starting at the checked wall at prime **299,993**, fifteen touching rectangle certificates prove **88,158 successive prime-2 wall values are 1**, through prime **1,499,977**. The first block is [Fermat's 4,331-append receipt](https://github.com/eliottcassidy2000/math/blob/73e333dfe59b7d69af69f7e95e91a308bcc6aaed/research/fermat-gilbreath-whole-rectangle-height-cooling-opposite-boundary.md); the other fourteen add **83,827** appends. A separate literal recurrence checks every true wall value through the same endpoint. The final block reaches the chosen sieve limit and is not described as a failure or a maximal block on the infinite prime tape.

## What composes

At an anchor with right edge w, fold only the new consecutive half-gaps to obtain the short opposite boundary a_1,…,a_D. Its running maximum, together with the maximum of w, gives the joint cap H. For each height from H down to 2, choose the first positive old-edge entry at least D columns after both the preceding cut and the final old entry ≥ that height. These are Fermat's marked cap-removal cuts. Reaching the end of the height list proves all D final even half-entries are binary, and hence every new wall value is 1 when the anchor wall is 1.

The cut sequence is nondecreasing in both H and D, in the sense that adding an initial higher cap stage can only delay the subsequent stages, and increasing D delays each eligible cut. The opposite-boundary cap cannot decrease as more gaps are appended. Consequently the first failure of this specific uniform-cap rule proves maximality of the preceding width **for that rule and that anchor**. It does not rule out stronger joint-state or multi-cap tests, nor does this greedy policy claim to optimize the entire chain. Rolling the edge at a certified endpoint gives the named input for the next block. The checker explicitly compares the literal wall value at every intervening append, but these values are not used to select the cuts.

| Anchor | Last prime | Old edge length | Appends | Old cap | Future apex cap | Joint cap | Max full raw gap | Final cut (zero-based) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 299993 | 354383 | 25995 | 4331 | 5 | 7 | 7 | 86 | 25991 |
| 354383 | 384697 | 30326 | 2332 | 7 | 14 | 14 | 112 | 30324 |
| 384697 | 455261 | 32658 | 5442 | 6 | 7 | 7 | 100 | 32657 |
| 455261 | 500317 | 38100 | 3462 | 12 | 6 | 12 | 114 | 38094 |
| 500317 | 569201 | 41562 | 5194 | 9 | 4 | 9 | 88 | 41553 |
| 569201 | 647081 | 46756 | 5844 | 8 | 9 | 9 | 98 | 46751 |
| 647081 | 735211 | 52600 | 6573 | 6 | 9 | 9 | 82 | 52597 |
| 735211 | 796853 | 59173 | 4550 | 7 | 14 | 14 | 78 | 59158 |
| 796853 | 875783 | 63723 | 5791 | 12 | 7 | 12 | 100 | 63715 |
| 875783 | 955483 | 69514 | 5792 | 2 | 13 | 13 | 92 | 69513 |
| 955483 | 1086251 | 75306 | 9412 | 4 | 9 | 9 | 90 | 75303 |
| 1086251 | 1148261 | 84718 | 4458 | 20 | 3 | 20 | 106 | 84715 |
| 1148261 | 1252063 | 89176 | 7430 | 9 | 13 | 13 | 96 | 89169 |
| 1252063 | 1446833 | 96606 | 13798 | 8 | 7 | 8 | 132 | 96596 |
| 1446833 | 1499977 | 110404 | 3749 | 11 | 19 | 19 | 110 | 67495 |

In particular, the block from 1,252,063 certifies 13,798 appends even though it contains a raw gap of 132: the opposite boundary is at most 7 and the old edge at most 8. Conversely the block at 1,086,251 has opposite boundary cap just 3, but its old edge reaches 20. These two bottlenecks cannot be replaced by one raw gap statistic. The new unresolved arithmetic question is whether actual prime prefixes systematically admit another certified anchor; neither repeated success to this scale nor the literal finite check provides a uniform reentry theorem.

## Reproducible integer replay

The last row stops at the greatest prime below the chosen horizon 1,500,000. Each emitted tuple is [anchor, last, old length, append count, cap at the eventual test stop, joint cap of certified block, maximum full raw gap, future boundary cap, old edge cap, all cut positions]. The cap at the eventual test stop is an auxiliary debug field; the certificate uses the following field.

```js
function certRun(limit,steps,start){
const C=new Uint8Array(limit+1),P=[];
for(let i=2;i<=limit;i++)if(!C[i]){P.push(i);if(i*i<=limit)for(let j=i*i;j<=limit;j+=i)C[j]=1;}
const A=new Int32Array(P.length),B=new Int32Array(P.length);
function push(a,L,h){let v=a[0];a[0]=h;for(let i=1;i<=L;i++){let x=a[i],y=a[i-1]-v;a[i]=y<0?-y:y;v=x;}}
let idx=2,L=1,W=1;A[0]=1;
function advance(){idx++;push(A,L,(P[idx]-P[idx-1])/2);W=Math.abs(W-2*A[L++]);if(W!==1)throw Error('wall '+P[idx]);}
while(P[idx]<start)advance();
if(P[idx]!==start)throw Error('anchor');
const out=[];
for(let b=0;b<steps;b++){
 const next=new Int32Array(L+1),last=new Int32Array(128);last.fill(-1);next[L]=-1;let M=0;
 for(let i=L-1;i>=0;i--){const x=A[i];next[i]=x?i:next[i+1];if(x>M){for(let h=M+1;h<=x;h++)last[h]=i;M=x;}}
 function cut(H,D){let t=-1,q=[];for(let h=H;h>=2;h--){let j=Math.max(t,last[h])+D;if(j>=L||next[j]<0)return null;t=next[j];q.push(t);}return q;}
 let best=0,Q=[],H=Math.max(M,2),bestH=0,raw=0,rawBest=0,Hfuture=0,futureBest=0;
 for(let d=1;idx+d<P.length;d++){
   const g=P[idx+d]-P[idx+d-1];raw=Math.max(raw,g);
   push(B,d-1,g/2);Hfuture=Math.max(Hfuture,B[d-1]);H=Math.max(H,Hfuture);
   if(H>=128)throw Error('cap larger than storage');const q=cut(H,d);
   if(!q)break;best=d;Q=q;bestH=H;rawBest=raw;futureBest=Hfuture;
 }
 if(!best)break;out.push([P[idx],P[idx+best],L,best,H,bestH,rawBest,futureBest,M,Q]);for(let j=0;j<best;j++)advance();
}return out;
}
const out=certRun(1500000,20,299993);
if(out.length!==15 || out.at(-1)[1]!==1499977 ||
   out.reduce((s,r)=>s+r[3],0)!==88158 ||
   out[13][3]!==13798 || out[13][6]!==132) throw Error("certificate mismatch");
console.log(JSON.stringify(out));
```

The [guarded-computation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) points to the distinction between an actual opposite diagonal and a generic cone. Three archive comparisons guide the reentry test: [the exact collar boundary read](https://github.com/eliottcassidy2000/math/commit/d49a906fdd542396d63e357063b036cf643b8d05) warns against replacing the known boundary by a generic local wall; [inverse Pascal reserve](https://github.com/eliottcassidy2000/math/commit/91d182aedaa06d1eea2a77dd30a45a1fbdd398c6) distinguishes period-compressed read costs from a height certificate; [guarded chord computation](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209) separates a valid local update from the existence of a next update. The [fixed cap-four and cap-six ceilings](https://github.com/eliottcassidy2000/math/blob/d31093b55768b9f602cb07840c882b2267a4bb1e/research/gilbreath-full-gap-four-six-exact-prime-run-maxima.md) limit the supply of long runs of literally small gaps; here real longer blocks need not have small raw gaps.
