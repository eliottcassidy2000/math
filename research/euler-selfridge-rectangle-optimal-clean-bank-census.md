# The 1,040 optimal two-rectangle Selfridge banks

In [Gauss's disjoint rectangle model](gauss-selfridge-alias-pool-rectangles-sharp-fault-budget.md), classify the true cover against its 29 false aliases. Two clean rectangle reports are optimal. There are **1,040** unordered optimal physical banks, split as follows by row partition and how many column labels the two rectangles share:

| Row partition | Disjoint column pairs | One shared column | Same column pair |
| --- | ---: | ---: | ---: |
| 01 / 23 | 192 | 112 | 16 |
| 02 / 13 | 240 | 144 | 16 |
| 03 / 12 | 192 | 112 | 16 |

In particular one need not use disjoint column pairs: 416 optimal banks reuse at least one column label while remaining disjoint as physical phase sets. The balanced even/odd row split has the largest number of choices. Shared column labels are not reused raw observations, because their two row sets are disjoint.

Each row has a one-row alias, so two rectangles must partition the four rows into pairs. Moreover at least one row of each rectangle has two one-row aliases whose dark column sets are disjoint, forcing two columns in each rectangle. Test each candidate by intersecting its rectangle with all 29 explicit dark sets; the two verdict masks must union to the entire alias bank. This is exhaustive for two clean reads, not a classification of six-step feedback trees.

```js
const P=[3,5,7,13,19,37,73],K=[];
const T=[[5,11,8,6,72],[3,11,11,6,9]];
for(const [t,R] of T.entries())for(let a=0;a<3;a++)for(let b=0;b<5;b++){
 const r=[a,b,...R];if(P.every((p,i)=>78557%p===r[i]))continue;
 K.push({t,a,b,r});
}
const pow=P.map(p=>Array.from({length:36},(_,i)=>Number((2n**BigInt(i))%BigInt(p))));
const dark=r=>Array.from({length:36},(_,i)=>i).filter(i=>P.every((p,j)=>(pow[j][i]*r[j]+1)%p!==0));

const darks=K.map(({r})=>dark(r));
const singles=Array.from({length:4},(_,r)=>darks.filter(D=>D.every(n=>n%4===r)));
const R=[];
for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)for(let x=0;x<9;x++)for(let y=x+1;y<9;y++){
 if(![a,b].every(r=>singles[r].every(D=>D.some(n=>[x,y].includes(n%9)))))continue;
 const S=[a,b].flatMap(r=>[x,y].map(z=>9*r+z));
 const score=darks.map(D=>+D.some(n=>S.includes(9*(n%4)+n%9)));
 R.push({a,b,x,y,S,score});
}

const H=R.map(o=>o.score.reduce((a,x,i)=>a|(x<<i),0));

const good={};for(const [a,b,c,d] of [[0,1,2,3],[0,2,1,3],[0,3,1,2]]){
 const L=R.map((z,i)=>[z,i]).filter(([z])=>z.a===a&&z.b===b), U=R.map((z,i)=>[z,i]).filter(([z])=>z.a===c&&z.b===d);
 const counts={};
 for(const [A,i] of L)for(const [B,j] of U)if((H[i]|H[j])===536870911){
 const t=+(A.x===B.x||A.x===B.y) + +(A.y===B.x||A.y===B.y);
 counts[t]=(counts[t]??0)+1;}
 good[[a,b,c,d].join("")]=counts;
}const expected={"0123":{"0":192,"1":112,"2":16},"0213":{"0":240,"1":144,"2":16},"0312":{"0":192,"1":112,"2":16}};
if(JSON.stringify(good)!==JSON.stringify(expected))throw Error("bank census");
```
