# The seven-phase quartic escape survives three more wheel primes

The [original two-palette escape](https://github.com/eliottcassidy2000/abstract-structures/blob/99c1c21e4153614e1319cd07dc1883b8888e0ed5/concepts/guarded-computation/gilbreath-quartic-palette-switch-least-period-seven.md) changes the set of offsets with the quartic address j. To extend the old wheel it is necessary to pin the *integer representatives* of the aliases. Use d+1155 for each duplicated owner d. Keep only the two named palettes: all eight owners duplicated, or request +68 and duplicate all owners except 8. A stop means all 16 offsets are divisible by at least one bank prime at the same j, using potentially different primes for different offsets.

Adjoin 17,19,23 to the original wheel. At **b=29,823,851** (residues **4061,3,7,4** modulo **15015,17,19,23**) the original two palettes still stop only on phases **6 and 2 mod 7**, respectively. So keep +68 on phases 5,6,0 and the fully duplicated palette on phases 1–4. Both palettes are also clear at both handoffs and at each preceding phase. In particular adding the three primes does **not** repair the two-checkpoint handoff guard. This extends the [five-prime guarded escape](https://github.com/eliottcassidy2000/math/blob/c1af9fc9f1899228051c9a75e6df590ed64e57fd/research/gilbreath-quartic-seven-phase-guarded-single-toggle-transport.md), which does not pin integer representatives at the added primes.

Among intercepts modulo the enlarged wheel, exactly 168 admit a period-seven escape with these two palettes, 96 with a check at the switch phase, and 24 with the switch-plus-previous guard. No three-phase guard works in this restricted family. The unrestricted seven-phase escape is still minimal: the old wheel already forbids shorter periods and every new-wheel escape is also an old-wheel escape. There is no assertion that the displayed tracks consist of consecutive primes.

## Exact decomposition

Fix b modulo the old wheel. For each possible shift s there, record the offsets left uncovered by the old primes. The old roots for f(j)=s−b give a set of phases mod 7. For each additional prime q independently compute the finite sets of uncovered-offset masks that arise from shifts b+f(j) mod q. The old phase set becomes a stopping phase set exactly when one can choose a mask per added prime whose union covers every leftover offset. This is CRT on j. An old intercept whose two stop projections intersect cannot regain an escape by adding primes, so only the 126 surviving old intercepts need testing. The exact survivor counts through 17,19,23 are 28,56,168 with their respective full periods; they are not comparable without normalizing the periods.

All 168 final cases have two distinct singleton stopping phases. On each of the two open arcs between those phases the active palette must switch at least once. A handoff that checks h consecutive phases including the switch needs h phases in that open arc where both palettes are clear. Conversely if both open arcs have at least h such phases, switch once within each. This proves the guard counts by the shorter circular separation of the two singleton phases.

## Replay

```js
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22];
const P=[3,5,7,11,13],M=15015, S=[],R=Array.from({length:M},()=>[]);
const hit=(s,d,p)=>p.some(q=>(s+d)%q===0);
for(let s=0;s<M;s++)if(D.every(x=>hit(s,x,P))){
 const a=D.reduce((v,x,i)=>v|(hit(s,x,P.slice(0,4))?1<<i:0),0);
 const c=N.reduce((v,x,i)=>v|(hit(s,x,P)?1<<i:0),0);
 S.push([s,a,c]);
}
for(let j=0;j<M;j++)R[((j*j%M)**2+3*j)%M].push(j);
const O=Array.from({length:256},(_,i)=>i).filter(e=>!(e&(e>>4)&15));
const B=O.map(e=>S.filter(([s,a,c])=>(a|e)===255&&(c&e)===e).map(x=>x[0]));

const old=R.map(J=>J.reduce((v,j)=>v|1<<(j%7),0));
const extras=[];
const palettes=[0,8].map(e=>D.concat(D.filter((_,i)=>!(e>>i&1)).map(d=>d+1155),N.filter((_,i)=>e>>i&1)));
const traces=palettes.map(L=>Array.from({length:M},(_,s)=>L.filter(d=>!hit(s,d,P))));
const pairs=[];
for(let b=0;b<M;b++){
 let a=0,c=0;
 for(const s of B[0])a|=old[(s-b+M)%M];
 for(const s of B[8])c|=old[(s-b+M)%M];
 if(!(a&c))pairs.push([b,a,c]);
}

const out=[];let prev=pairs.map(([b,a,c])=>[b,[],a,c]);
const QQ=[17,19,23];
for(let i=0;i<QQ.length;i++){
 const Q=QQ.slice(0,i+1),q=Q.at(-1), next=[];
 const groups=traces.map(A=>A.flatMap((U,s)=>{
   if(!U.length)return [];
   const opt=Q.map(p=>Array.from({length:p},(_,r)=>U.reduce((m,d,z)=>m|( (r+d)%p===0?1<<z:0),0)));
   const max=opt.reduce((sum,o)=>sum+Math.max(...o.map(x=>x.toString(2).replaceAll("0","").length)),0);
   if(max<U.length)return [];
   return [[s,(1<<U.length)-1,opt]];
 }));
 const T=Q.map(p=>Array.from({length:p},(_,b)=>[...new Set(Array.from({length:p},(_,j)=>(b+j**4+3*j)%p))]));
 for(const [b,d,a,c] of prev)for(let k=0;k<q;k++){
   const ds=d.concat(k);const vals=[a,c].map((v,z)=>{
     for(const [s,full,opt] of groups[z]){
       const w=old[(s-b+M)%M];if((w&~v)===0)continue;
       let A=[0];for(let h=0;h<Q.length;h++){
         A=[...new Set(A.flatMap(x=>T[h][ds[h]].map(m=>x|opt[h][m])))];
         if(A.includes(full)){v|=w;break;}
       }
       if(v===127)break;
     }
     return v;
   });
   if(!(vals[0]&vals[1]))next.push([b,ds,...vals]);
 }
 out.push([q,next.length,next[0],groups.map(x=>x.length)]);
 prev=next;
}
const hist=prev.reduce((a,x)=>(a[x[2]+","+x[3]]=(a[x[2]+","+x[3]]??0)+1,a),{});
if(JSON.stringify(out)!=="[[17,28,[941,[3],32,8],[240,258]],[19,56,[941,[3,7],32,8],[1572,1515]],[23,168,[941,[3,7,4],32,8],[2572,2709]]]"
 || Object.keys(hist).length!==7 || Object.values(hist).some(x=>x!==24)
 || !prev.some(([b,d,a,c])=>b===4061&&d.join()==="3,7,4"&&a===64&&c===4))throw Error("census");
let one=0,two=0,three=0;
for(const [b,d,a,c] of prev){
 const u=31-Math.clz32(a),v=31-Math.clz32(c),dist=Math.min((u-v+7)%7,(v-u+7)%7);
 if(dist>=2)one++;if(dist>=3)two++;if(dist>=4)three++;
}
if([one,two,three].join()!=="96,24,0")throw Error("guard histogram");
```
