# Exact first recombining diamond over the width-eight 770 prefix

Freeze the three-block width-eight prefix (50,10)^4, 210^8, (770,10)^4 with C=10 and K=40. Append two blocks with strict depth-eight local first hits at the new seams and require two distinct continuations to meet at the same final *integer* offset. Allow either full or even-site alternating masks independently on each branch. Full marks lie in 90 mod 120 and alternating marks in 50 mod 120, forced by the ternary wheel (stationary full, or alternating the two opposite residues). The marks E,F satisfy E>1540, F>2E.

**Exact result.** Requiring one common omitted residue per prime for both continuations, the sharp largest mark is **15,530**. The unique unordered optimal pair uses two alternating blocks on each branch:
```
(4250, 15530)   and   (5930, 13850).
```
Both merge at offset **84,240**. The union has **55** addresses and is admissible on every prime wheel. A common wheel-safe representative modulo the product of primes through 53 is 25835682686036907149. The cheapest common third continuation after this merge is an alternating block marked **38,570**, or a full block marked **49,770** if the next mask must be full. In each case its mark exceeds twice the last mark on both incoming branches.

If the two branches may pick separate omitted residues, the optimal cap instead falls to **10,490**, uniquely with alternating pairs (3770,10490) and (4250,10010). They merge at 62,160, but their union fills both wheels at 13 and 19. Merely joining the exact offsets is not enough to glue the omission banks.

The [finite two-continuation construction](https://github.com/eliottcassidy2000/math/blob/0d92ccb654518d444c3445776ccceb10fd2553dc/research/gilbreath-third-mask-two-possible-continuations-shared-origin.md) lets branches differ in terminal address. The [recombining diamond theorem](https://github.com/eliottcassidy2000/math/blob/7fae4d2c17d452a83af037dd5496ab5e7b52e87a/research/ramanujan-gilbreath-shared-origin-recombining-diamonds.md) gives abundant late shared-origin mergers without a sharp finite cap. This fills the smallest two-block test over the fixed prefix. It is only a gap-tape calculation.

## Exact replay

The largest possible number of addresses in the union is 56: a common initial 25, two extensions with 16 new addresses each, one common exit. Thus no prime beyond 56 can fill the wheel. The next-continuation test uses primes through 63 because the winning union has 55 addresses and a new block adds eight. The scan runs to the observed feasible cap inclusive, groups by **integer** offset, and tests all masks, not only the winning alternating case.

```js
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>1;};
const P=Array.from({length:55},(_,i)=>i+2).filter(prime);
const tape=(D,t)=>Array.from({length:8},(_,i)=>!t&&i%2?10:D);
const base=[...tape(50,0),...tape(210,1),...tape(770,0)];
const offsets=(g)=>{let o=[0];for(let v of g)o.push(o.at(-1)+v);return o;};
const full=(a,p)=>new Set(a.map(x=>x%p)).size===p;
const passes=a=>P.every(p=>!full(a,p));
function lists(cap){
 const bins=new Map();
 for(const a of [0,1])for(const b of [0,1])for(let E=a?90:50;2*E<cap;E+=120){
   if(E<=1540)continue;
   const g=[...base,...tape(E,a)];
   if(!passes(offsets(g)))continue;
   for(let F=b?90:50;F<=cap;F+=120){
    if(F<=2*E)continue;
    const h=[...g,...tape(F,b)], X=offsets(h);
    if(!passes(X))continue;
    const Y=bins.get(X.at(-1))??[];
    Y.push({mark:[a,b,E,F],X,g:h});bins.set(X.at(-1),Y);
   }
 }
 const rows=[];
 for(const [end,bin] of bins)for(let i=0;i<bin.length;i++)for(let j=i+1;j<bin.length;j++){
   const a=bin[i],b=bin[j], cap=Math.max(a.mark[3],b.mark[3]), U=[...new Set([...a.X,...b.X])];
   rows.push({end,cap,a:a.mark,b:b.mark,poolBad:P.filter(p=>full(U,p)),points:U.length});
 }
 return rows.sort((a,b)=>a.cap-b.cap);
}
const R=lists(15530), J=R.filter(x=>!x.poolBad.length), check=(x,y)=>{
 if(JSON.stringify(x)!==JSON.stringify(y))throw Error(JSON.stringify([x,y]));
};
check(R.length,10);
check(J,[{end:84240,cap:15530,a:[0,0,4250,15530],b:[0,0,5930,13850],poolBad:[],points:55}]);
check(R[0],{end:62160,cap:10490,a:[0,0,3770,10490],b:[0,0,4250,10010],poolBad:[13,19],points:55});
const paths=J.flatMap(x=>[x.a,x.b]).map(([a,b,E,F])=>[...base,...tape(E,a),...tape(F,b)]);
const U=[...new Set(paths.flatMap(offsets))];
const Q=Array.from({length:63},(_,i)=>i+2).filter(prime);
const next=[];for(let t=0;t<2;t++)for(let E=t?90:50;E<=49770;E+=120){
 if(E<=31060)continue;
 const A=[...U,...offsets(tape(E,t)).map(x=>x+84240)];
 if(Q.every(p=>!full(A,p))){next.push([t,E]);break;}
}
check(next,[[0,38570],[1,49770]]);
for(const G of paths)for(let start=0;start<32;start+=8){
 let L=G.slice(start,start+9),old=L[0],reads=[old];
 while(L.length>1){L=L.slice(1).map((x,j)=>Math.abs(x-L[j]));reads.push(L[0]);}
 check(reads.findIndex(x=>x>old),8);
}
const r=25835682686036907149n;
if(P.some(p=>U.some(x=>(r+BigInt(x))%BigInt(p)===0n)))throw Error('bad CRT witness');
```
