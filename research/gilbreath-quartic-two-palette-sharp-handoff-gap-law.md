# Alternating stop gaps give exact two-palette quartic wheel handoffs

The [seven-phase min-plus computation](https://github.com/eliottcassidy2000/math/blob/c10aa0f00a868b4d92c49a2ecf6733ace6174a14/research/gilbreath-quartic-seven-phase-toggle-cost-and-no-multilap-three-guard.md) allows all 81 palettes. Here restrict to an unordered pair of palettes related by **one actual request addition or removal**. Stop flags refer to projected phases of d dividing 15,015, not actual prime occurrences. The handoff guard is any contiguous window of w phases including the first new phase.

## A gap formula, not a transfer matrix

If both palettes stop at a common phase, no schedule exists. Otherwise merge their two labelled stop sets in cyclic order. Each stop forces the opposite palette at that phase. If both sets are nonempty, between successive stops with opposite colors one must change palette an odd number of times, and the minimum is one. Between stops with the same color the minimum is zero. A guard cannot include either kind of stop, since it must be clear for both palettes. Therefore an opposite-color gap of cyclic distance g allows a single switch iff g>w; it has exactly g−w possible positions when it does. The exact largest width is min(g)−1 over the opposite-color gaps, the minimum toggle count is the number of such gaps, and the number of minimum-toggle schedules is the product of g−w. Every gap choice is independent. The placement of the guard relative to the switch changes positions but not their count. If one palette never stops, the constant schedule handles the model separately.

## Quartic census

The stop projections come from the same named shifts as the joint alias-switch theorem, with all 15,015 intercepts. The table counts intercepts admitting at least one adjacent palette pair, admissible (intercept,pair) choices, and indexed minimum-toggle schedules summed over those choices (not taken modulo rotation).

| Period | Guard width | Intercepts | Pairs | Schedules |
|---:|---:|---:|---:|---:|
| 7 | 1 | 336 | 9072 | 36288 |
| 7 | 2 | 96 | 2592 | 3888 |
| 11 | 1 | 672 | 18144 | 158760 |
| 11 | 2 | 504 | 13608 | 58968 |
| 11 | 3 | 168 | 4536 | 9072 |
| 21 | 1 | 658 | 18144 | 749088 |
| 21 | 2 | 538 | 14904 | 443880 |
| 21 | 3 | 312 | 8424 | 268272 |
| 21 | 4 | 312 | 8424 | 173664 |
| 21 | 5 | 312 | 8424 | 95904 |
| 21 | 6 | 72 | 1944 | 34992 |
| 21 | 7 | 72 | 1944 | 19440 |
| 21 | 8 | 72 | 1944 | 7776 |

The [four-checkpoint existence at period 21](https://github.com/eliottcassidy2000/math/blob/34c2a91bdd9da2b35de4514ba3a724730a72f7d0/research/gilbreath-quartic-four-checkpoint-guard-minimum-repeat-twenty-one.md) can therefore be strengthened within this restricted family: guard **eight** works at period 21 with only two toggles, and no adjacent two-palette schedule can handle nine. At b=148 use the fully duplicated palette and the single request −24. Their only stop phases are 6 and 18. For the guard [p−3,p+4], switch to −24 at phase 1 and back at 10. The guards lie inside the two opposite-color gaps of distances 9 and 12. They offer respectively one and four switch positions. This does not rule out nine with a larger menu, nor does it assert prime realization.

## Replay

```js

const Q=15015,P=[3,5,7,11,13],D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],norm=x=>((x%Q)+Q)%Q;
const S=[];
for(let s=0;s<Q;s++)if(D.every(d=>P.some(p=>(s+d)%p===0))){
 const bit=(L,B)=>L.reduce((m,d,i)=>m|(B.some(p=>(s+d)%p===0)?1<<i:0),0);S.push([s,bit(D,P.slice(0,4)),bit(N,P)]);
}
const E=Array.from({length:256},(_,x)=>x).filter(x=>!(x&(x>>4)&15));
const B=E.map(x=>S.filter(([s,a,b])=>(a&(255^x))===(255^x)&&(b&x)===x).map(([s])=>s));
const edges=E.flatMap((x,i)=>E.flatMap((y,j)=>j>i&&((x^y)&((x^y)-1))===0?[[i,j]]:[]));
function calc(d){
 const R=new Uint32Array(Q);for(let j=0;j<Q;j++)R[norm(norm(j*j)**2+3*j)]|=1<<(j%d);
 const ans=Array.from({length:d},()=>({ict:0,pairs:0,total:0,wit:null}));const primary={};
 for(let b=0;b<Q;b++){
 const M=B.map(L=>L.reduce((m,s)=>m|R[norm(s-b)],0)), active=Array(d).fill(false);
 for(const [i,j] of edges){
  const l=M[i],r=M[j];if(l&r||!l||!r)continue;
  const v=[];for(let p=0;p<d;p++)if(((l|r)>>p)&1)v.push([p,(l>>p)&1]);
  const gaps=[];for(let k=0;k<v.length;k++){const [p,c]=v[k],[p1,c1]=v[(k+1)%v.length];if(c!==c1)gaps.push((p1-p+d)%d);}
  const maxW=Math.min(...gaps)-1;
  for(let w=1;w<=maxW;w++){
   const count=gaps.reduce((n,g)=>n*(g-w),1);const z=ans[w];z.pairs++;z.total+=count;
   if(!z.wit)z.wit=[b,E[i],E[j],l,r,gaps,count];active[w]=true;
   const label=w+":"+gaps.length;primary[label]=(primary[label]??0)+1;
  }
 }
 for(let w=1;w<d;w++)if(active[w])ans[w].ict++;
 }
 return [d,ans.flatMap((x,i)=>x.ict?[[i,x]]:[]),primary];
}

const count=[7,11,21].map(d=>{const [,r]=calc(d);return [d,r.map(([w,{ict,pairs,total}])=>[w,ict,pairs,total])];});
if(JSON.stringify(count)!=="[[7,[[1,336,9072,36288],[2,96,2592,3888]]],[11,[[1,672,18144,158760],[2,504,13608,58968],[3,168,4536,9072]]],[21,[[1,658,18144,749088],[2,538,14904,443880],[3,312,8424,268272],[4,312,8424,173664],[5,312,8424,95904],[6,72,1944,34992],[7,72,1944,19440],[8,72,1944,7776]]]]")throw Error('two-palette counts');
```
