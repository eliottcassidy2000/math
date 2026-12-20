# Five weighted cuts rule out 17 guards with mobile 61681

This replaces the recursive lower-bound tail in the [single-mobile-guard 18-prime construction](https://github.com/eliottcassidy2000/math/blob/2132d6c87268197fc92961df5ad21bfcab64834f/research/lagrange-brier240-mobile-order40-eighteen-guard-optimum.md). It extends the [fixed-phase weighted certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/a25cd671fd2102c2ab03ea7ecc07f161b20243db/abstract-concepts/brier240-weighted-phase-capacity-and-erasure-register.md) to the new budget and inventory. It certifies nonexistence even for fractional covers with at most one unit of phase weight per prime and total weight at most the budget.

For any nonnegative cell weights, order the per-prime maximum weighted phase hits. With b movable slots, even a fractional assignment supplies at most the sum of the b largest maxima: the linear objective under bounds 0 ≤ x_i ≤ 1 and sum x_i ≤ b fills those slots greedily. The demand is the sum of weights. Unit weights suffice except for five fixed-row deletion boards. The nonnegative integer witnesses below close all five, with no branch search.

| Fixed guards omitted | Demand | Maximum supply |
| --- | ---: | ---: |
| 241, 4562284561 | 16 | 14 |
| 241, 1321 | 20 | 14 |
| 241, 61 | 17 | 13 |
| 4562284561 | 18 | 16 |
| 241 | 32 | 30 |

The board index orders cells by minus sheet then plus sheet, with increasing exponent on each. Zero weights mean a cell is not needed for that certificate. The explicit 18-guard construction in the linked proof still attains the integral optimum. This statement fixes the non-mobile phases whenever retained; it does not cover arbitrary phase changes.

```js
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
const B=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240],[61681,40]];
const Z=(1n<<480n)-1n, mod=(v,m)=>(v%m+m)%m;
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
function mask(d,r,s){let z=0n;for(let e=0;e<240;e++){if(e%d===r)z|=1n<<BigInt(e);if(e%d===s)z|=1n<<BigInt(240+e);}return z;}
const old=A.map(a=>mask(...a.slice(1))), bank=B.map(([p,d])=>Array.from({length:d},(_,r)=>mask(d,r,(r+d/2)%d)));

const W=[[[241,4562284561],5,[0,0,0,1,0,0,1,0,0,0,1,0,0,0,1,0,1,1,0,1,0,1,2,2,2,2],16,14],[[241,1321],5,[0,0,1,1,0,0,1,0,0,0,1,0,0,0,1,0,1,1,0,1,0,0,2,2,2,2,2,2],20,14],[[241,61],5,[0,0,0,1,0,0,1,0,0,0,0,0,0,0,1,0,1,1,0,1,0,0,2,1,2,2,2,2],17,13],[[4562284561],4,[0,1,0,1,1,1,0,0,1,0,1,1,0,0,3,2,3,3],18,16],[[241],4,[1,1,1,1,1,1,2,1,1,1,1,1,1,1,2,1,1,2,1,1,1,1,3,4],32,30]];
let n=0;
for(let m=0;m<1<<A.length;m++){
 const b=17-(A.length-pc(BigInt(m)));if(b<0||b>7)continue;
 const H=Z^old.reduce((z,x,i)=>m>>i&1?z:z|x,0n);
 const holes=[];for(let i=0;i<480;i++)if((H>>BigInt(i))&1n)holes.push(i);
 function caps(u){return bank.map(X=>Math.max(...X.map(x=>holes.reduce((s,i,j)=>s+(((x>>BigInt(i))&1n)?u[j]:0),0)))).sort((x,y)=>y-x).slice(0,b).reduce((x,y)=>x+y,0);}
 if(caps(holes.map(()=>1))<holes.length)continue;n++;
 const omit=A.filter((_,i)=>m>>i&1).map(x=>x[0]);
 const [_,B,U,D,C]=W.find(([o])=>o.join()===omit.join());
 if(b!==B||U.length!==holes.length||U.reduce((a,v)=>a+v,0)!==D||caps(U)!==C||C>=D)throw Error("weighted certificate");
}
if(n!==5)throw Error("unit scan");
```
