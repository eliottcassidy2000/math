# Integer orbit totals attain the row-155 no-reread ceiling

[The capacity upper bound](https://github.com/eliottcassidy2000/math/blob/785a89b5639578f3c3b94db4f4fc370a5ae8b612/research/weil-gilbreath-row155-distinct-uniform-four-pair-capacity.md) leaves distance 2240 (56 uniform periods) as the largest possible for repetition-free uniform balanced banks. Here is an *integer orbit-total* solution at that value: each type gets an integer count no greater than its physical inventory. Averaged within each type it attains all 190 distance constraints at once. This rules out aggregate orbit-total integrality as an additional obstruction at the ceiling. It is not an actual 4256-mask bank.

Canonical type order is the [seven named word classes](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/research/gilbreath-row155-all-lies-uniform-cut-period.md) with shore exchange and complement normalized. Counts:
```
type      inventory  selected
0000226         9         2
0011116         9         9
0011134        90        90
0011332        15        15
0101035        24        24
0101215       216       176
0101233       240       240
0200026         6         4
0200224       135       110
0211114       135       135
0211132        90        90
0211330         1         1
2000026        36        20
2000224       810       648
2011114       810       462
2011132       540       424
2011330         6         6
2101015       432       388
2101033       240       222
2101213      2160      1190
```
The counts total 4256. For every pair, let s_i be the number of actual orbit-i masks separating it. The table gives exactly sum_i selected_i*s_i/inventory_i=2240; the following replay checks this with integers. Because actual mask selections need not supply their average separations, the remaining task is to realize one such profile without fractional averaging, possibly breaking each full orbit into smaller suborbits.

```js
const W=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const cat=[[2,3,4,5],[7,9],[8],[0],[10,13,14],[6,18,19],[1,11,12,15,16,17]],sw=[0,1,3,2,5,4,6];
const keys=["0000226","0011116","0011134","0011332","0101035","0101215","0101233","0200026","0200224","0211114","0211132","0211330","2000026","2000224","2011114","2011132","2011330","2101015","2101033","2101213"], X=[2,9,90,15,24,176,240,4,110,135,90,1,20,648,462,424,6,388,222,1190];
const inv=Array(20).fill(0), B=Array.from({length:190},()=>Array(20).fill(0));
function bit(x){let b=0;while(x){x&=x-1;b^=1;}return b;}
for(let m=0;m<32768;m++){
 const v=W.map(x=>bit(x&m));if(v.reduce((s,x)=>s+x,0)!==10)continue;
 const a=cat.map(L=>L.reduce((s,i)=>s+v[i],0)),b=a.map((x,i)=>cat[i].length-x);
 const k=keys.indexOf([a,b,sw.map(i=>a[i]),sw.map(i=>b[i])].map(t=>t.join("")).sort()[0]);
 if(k<0)throw Error("orbit");inv[k]++;
 for(let i=0,p=0;i<20;i++)for(let j=0;j<i;j++,p++)B[p][k]+=v[i]^v[j];
}
let L=inv.reduce((a,n)=>a*BigInt(n),1n);
if(X.reduce((a,b)=>a+b)!==4256||X.some((x,i)=>x<0||x>inv[i]))throw Error("inventory");
for(const t of B)if(t.reduce((a,n,i)=>a+BigInt(n*X[i])*(L/BigInt(inv[i])),0n)!==2240n*L)
 throw Error("distance");
```
