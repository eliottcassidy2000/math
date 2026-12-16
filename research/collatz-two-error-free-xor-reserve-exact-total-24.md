# A full-rank XOR triangle costs exactly one read over the optimal two-error bank

The twenty-table board at T=1373 can correct two errors using [23 products without a reserve](https://github.com/eliottcassidy2000/math/blob/0b7d61b2f8ad0b8164c8ecb80391abc617181939/research/collatz-physical-two-error-bank-optimal-nine-in-full-square.md), or 25 with [the particular repaired triangle pinned](https://github.com/eliottcassidy2000/math/blob/b623111cc953f2d94ee3490e0e231a33a7e4ecd9/research/collatz-two-error-pinned-repaired-xor-reserve-eight-fresh.md). If the triangle can be chosen freely, the exact optimum is **24 products**, including the fixed fourteen base products. The three reserve products in the witness are all fresh.

**Lower bound.** Drop twin 144. The other nine twins each need two more differences, and the complete quotient-boundary sweep shows each product contributes at most two. A 23-product bank would therefore use only maximum-score words among its nine fresh reads. Adjoin all fourteen base words to the maximum-score word set, allowing even physically unfactorable products in the upper envelope. There is not a single distinct-word XOR triple in the resulting set. A full-rank triangle needs three distinct nonzero words, so 23 is impossible even if the triangle can borrow base reads.

**Upper bound.** Add the ten explicit products below without enlarging the square. The three listed reserve words are 22806, 76234 and 94428; the last is the XOR of the other two with all four joint patterns present. The replay verifies all factors and all 190 pair distances.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n],v=6144n*1373n+1n,U=2124n*v-895n,N=v*U;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(x=>(x*N-mod(x*1229n-4n*1227n,6144n))/4n);m.push(...m.map(x=>x+12n));
const base=[[3612,0,"11211062577","12174161419"],[4032,0,"12230250084","12457281452"],[5704,0,"13792614953","15626833882"],[6016,-376,"14608841176","15560736583"],[6136,0,"14837216927","15626833882"],[6192,-387,"15036227487","15560736583"],[7176,0,"16337144513","16597564698"],[7224,0,"16018491489","17040966134"],[7316,0,"16299624757","16960325437"],[7316,-165,"15765420286","17535018754"],[7488,0,"16597564698","17047455144"],[7544,0,"16337144513","17448721862"],[7708,0,"16255618951","17917453517"],[7708,25,"16431430563","17725741884"]];
function evalRows(rows){return rows.map(([y,b,u,w])=>{const P=BigInt(y/4)*N+BigInt(b); u=BigInt(u);w=BigInt(w);if(u<1n||u>w||w>U||P!==u*w)throw Error('factor');return P;});}

const F=evalRows(base), R=U*U;
const E=evalRows([[5828,0,"13791990179","15967270943"],[3948,0,"8326048731","17917453517"],[4264,0,"8992470058","17917453517"],[7544,5,"16703129109","17066400479"],[5704,-10,"13780706386","15640337776"],[8064,0,"17006397408","17917453517"],[7488,-12,"16647334450","16996489170"]]);
const T=[["189499918808666723181","10767761007","17598822883"],["287593994427270674130","16533308046","17394824655"],["4874474481818147020","2162620220","2253966941"]].map(([p,x,z])=>{
 p=BigInt(p);x=BigInt(x);z=BigInt(z);
 if(p!==x*z||x<1n||x>z||z>U)throw Error('factor');
 return p;
});
const P=[...F,...E,...T], W=p=>m.reduce((w,d,i)=>w|Number(p/d&1n)<<i,0);
const score=w=>a.reduce((s,_,i)=>s+(i===5?0:((w^(w>>10))>>i&1)),0);
const pattern=(x,y)=>new Set(m.map((_,i)=>2*(x>>i&1)+(y>>i&1))).size;
if(new Set(P).size!==24||(W(T[0])^W(T[1])^W(T[2])))throw Error('product or identity');
if(pattern(W(T[0]),W(T[1]))!==4)throw Error('rank');
const dist=(A,i,j)=>A.reduce((d,p)=>d+Number((p/m[i]^p/m[j])&1n),0);
for(let i=0;i<20;i++)for(let j=0;j<i;j++)if(dist(P,i,j)<5)throw Error('distance');
for(let i=0;i<10;i++)if(dist(F,i,i+10)!==3)throw Error('base twin');
const cut=new Set([1n]);
for(const d of m)for(let p=d;p<=R;p+=d)cut.add(p);
const stock=new Set(F.map(W));
for(const p of cut){const w=W(p),s=score(w);
 if(s>2)throw Error('capacity');if(s===2)stock.add(w);
}
for(const x of stock)for(const y of stock)if(x<y&&(x^y)>y&&stock.has(x^y))throw Error('unexpected XOR');

```
