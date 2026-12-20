# The 19-for-8 plateau bank has a unique triple-only optimum

In the two disjoint raw windows 1–4 and 9–12, repetitions allowed, every optimum of length 19k at distance 8k (k positive) uses the **same eleven pool types with the same type multiplicities**. Each type is a pair of physical pools, so the individual choices need not be unique. At least eleven distinct physical masks are necessary. Exactly eleven inventories attain that support bound for every k. More strongly, **if each pool has at most three sites, the entire optimal multiset is unique**:
```
[3,5,6,8,2048,11,2816,13,3328,14,3584]
multiplicities: k times [1,1,1,1,2,1,2,1,2,5,2].
```
Masks are in raw coordinates with bit zero at raw position 1. All eight raw sites are used by every optimum, even when larger pools are allowed.

## Locking the type multiplicities

Use [Neményi's weighted witness](https://github.com/eliottcassidy2000/math/blob/a7cb56b2e197d43edffdf82e3f962c642a9d5e60/research/nemenyi-gilbreath-separated-pascal-nineteen-for-eight.md) and [Heraclitus's verified rank-nine witness matrix with two free variables](https://github.com/eliottcassidy2000/math/blob/3f42a7e14dd1dddf700e516529a8695e5b766596/research/heraclitus-gilbreath-separated-pascal-fixed-reread-all-distances.md). With zero weighted slack, only the eleven saturated types occur and the nine witnesses all hit exactly 8k. The common count vector therefore has the form k z + F(x,y)/8 in that note's class order. Relax each physical pair by counting a hit if either mask hits. Signatures 1542 and 3596 then force simultaneously x≥0 and x≤0. Signatures 1030 and 3084 similarly force x+y=0. The type counts are consequently k z exactly.

All eleven types occur, so a minimum-support bank must choose just one physical mask per type. Its vector is a multiple of the corresponding distance-eight candidate. Testing the 2^11 choices gives the same eleven inventories at every scale, with no need to enumerate large populations.

## Locking the actual pools under fan-in three

Number the types 0–10 and let b_i count uses of the second mask in type i. The cap forces b_9=b_10=0 (the forbidden masks are 15 and 3840). Signatures 262 and 2310 make b_4+b_6+b_8+b_10=4k. Signatures 2822 and 3334 force b_6+b_10≥b_4+b_8 and b_8+b_10≥b_4+b_6. Consequently b_6=b_8=2k and b_4=0.

For the left side let L=b_0+b_1+b_2+b_3+b_5+b_7+b_9. Signature 1537 gives L≥4k; 2573 gives L≤2(b_0+b_7) with b_9=0. Since those two counts have cap k, both equal k, and L=4k. Signature 3083 gives b_1+b_5≥b_0+b_2+b_3+b_7, hence b_1=b_5=k and b_2=b_3=0. This proves uniqueness. The forced multiset passes every raw signature at k=1 and thus at all k.

To see why raw sites cannot be dropped even if fan-in four is allowed, the eleven positive type counts already force sites 2,3,4,10,11,12. Signature 1537 requires at least 4k second-mask choices on the left, so raw site 1 is essential. Signature 262 similarly requires at least 4k second-mask choices on the right, forcing raw site 9.

## Exact small replay

```js

const w=x=>x?1+w(x&(x-1)):0,g=2062;
const P=x=>{let y=0;for(let i=0;i<12;i++)for(let j=0;j<=i;j++)if((i&j)===j&&(x>>j&1))y^=1<<i;return y;};
const d=[...new Set(Array.from({length:4096},(_,x)=>x).filter(x=>w(x)<=3).map(x=>P(x^g)&3855))].sort((a,b)=>a-b);
const Q=Array.from({length:15},(_,i)=>i+1).flatMap(x=>[x,x<<8]);

const W=[[2,2],[3078,2],[4,2],[1036,2],[8,2],[522,1],[2570,1],[14,2],[2048,5]];
const weight=q=>W.reduce((s,[x,v])=>s+v*(w(q&x)&1),0);
if(d.length!==93||d.includes(0)||P(2048)!==2048||
 W.some(([x])=>!d.includes(x))||W.reduce((a,[x,v])=>a+v,0)!==19||
 Q.some(q=>weight(q)>8))throw Error("dual");

const dot=(u,v)=>u.reduce((s,x,i)=>s+x*v[i],0);
const group=[];
for(const q of Q){const row=W.map(([x])=>w(x&q)&1);let c=group.find(t=>t.row.join()===row.join());if(c)c.q.push(q);else group.push({row,q:[q],wt:weight(q)});}
const U=group.filter(x=>x.wt===8),G=group.filter(x=>x.wt<8),PIV=[0,1,2,3,4,5,6,7,9],F=[[4,4],[0,0],[-4,-4],[-4,-4],[-8,0],[0,0],[0,-8],[4,4],[8,0],[0,0],[0,8]],R=[[2,2,-2,-2,-2,1,1,2,-3],[-2,2,2,2,-2,-1,-1,2,-1],[2,-2,2,2,-2,1,1,-2,1],[-2,-2,-2,2,2,1,1,2,1],[0,0,0,0,0,-4,4,0,4],[2,2,-2,2,2,-1,-1,-2,-1],[0,0,0,0,0,4,-4,0,4],[-2,2,2,-2,2,1,1,-2,-3],[2,-2,2,-2,2,-1,-1,2,3]],H=U.map((_,i)=>PIV.includes(i)?R[PIV.indexOf(i)]:Array(9).fill(0));
const step=[1,1,1,1,2,1,2,1,2,5,2];
for(let i=0;i<9;i++){const row=U.map(x=>x.row[i]);if(dot(row,step)!==8)throw Error("step");for(let j=0;j<9;j++)if(H.reduce((s,x,k)=>s+row[k]*x[j],0)!==(i===j?8:0))throw Error("right inverse");for(let j=0;j<2;j++)if(F.reduce((s,x,k)=>s+row[k]*x[j],0)!==0)throw Error("kernel");}
if(F[8].join()!=="8,0"||F[10].join()!=="0,8"||step.reduce((a,b)=>a+b)!==19)throw Error("normalization");
function row(x,C){return C.map(c=>Math.max(...c.q.map(q=>w(x&q)&1)));}
const constraints=d.map(x=>[row(x,U),row(x,G)]).filter(([u])=>dot(u,step)===8);
if(constraints.length!==17)throw Error("persistent constraints");

const F2=x=>F[0].map((_,j)=>F.reduce((s,f,i)=>s+row(x,U)[i]*f[j],0));
for(const [x,b] of [[1542,[16,0]],[3596,[-16,0]],[1030,[16,16]],[3084,[-16,-16]]])
 if(dot(row(x,U),step)!==8||String(F2(x))!==String(b))throw Error(x);
const pure=[];
for(let b=0;b<2048;b++){
 const Q=U.map((u,i)=>u.q[b>>i&1]);
 if(d.every(x=>Q.reduce((s,q,i)=>s+step[i]*(w(q&x)&1),0)>=8))pure.push(b);
}
if(String(pure)!=="483,843,1563,1611,1635,1637,1647,1803,1923,1926,1935")throw Error("inventory");
if(String(pure.filter(b=>U.every((u,i)=>w(u.q[b>>i&1])<=3)))!=="483")throw Error("fan-in");
```
