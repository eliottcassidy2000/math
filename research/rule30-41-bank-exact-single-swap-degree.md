# Exact single-swap degree of the 41-read Rule 30 bank

Take `crit` (distance-three phase pairs and supports) and `W` from the [linked verifier](https://github.com/eliottcassidy2000/math/blob/4c95c7c093a7777d61f259a6b722922aa05e00d7/research/rule30-pivot41-no-two-delete-one-insert-trade.md). A new column bans deleting any separating coordinate of each old distance-three pair it fails to separate. No higher-distance pair can fail under one swap. Taking these unions over every candidate class proves the exact neighborhood has 65 banks, without finding any class that replaces two old reads individually. Counts by deleted offset: {"102997":7,"130134":58}. This is local to the named bank.

```js
const offsets=[0,48453,17403,50379,42585,14969,56410,112827,19209,111829,38155,283,13077,118237,583,117344,35504,31126,6298,59389,114523,76734,80721,39473,108232,34053,22281,44258,64970,106855,4102,116743,110037,77776,65437,75250,105056,68398,28914,102997,130134];
const H0=65536,L0=2*H0,old=new Set(offsets.map(t=>t%H0)),adj=[];
for(let t=0;t<H0;t++){
 if(old.has(t))continue;
 let ban=0n;
 for(const [i,j,s] of crit)
  if(W[(i+t)&(L0-1)]===W[(j+t)&(L0-1)])
   for(const k of s)ban|=1n<<BigInt(k);
 for(let k=0;k<41;k++)if(!(ban>>BigInt(k)&1n))adj.push([k,t]);
}
if(JSON.stringify(adj)!==JSON.stringify([[40,2772],[40,3995],[40,4224],[39,4287],[40,7953],[40,8478],[40,8511],[40,8545],[40,9944],[40,10227],[39,10660],[40,11856],[39,15473],[39,16259],[40,16826],[40,17292],[40,17700],[40,18637],[40,22027],[40,22390],[40,23115],[40,24460],[40,24551],[40,28553],[40,29262],[40,29449],[40,29957],[40,32470],[40,32839],[40,32847],[40,33128],[40,34749],[40,35686],[40,36280],[40,38207],[40,38452],[40,40342],[40,41247],[40,41316],[40,42026],[40,42812],[40,43845],[40,45990],[39,46000],[39,46714],[40,48318],[40,50104],[40,52077],[40,52263],[40,53193],[40,53572],[40,54088],[40,55065],[40,56589],[40,57751],[40,58458],[40,58836],[40,60241],[40,61033],[40,61140],[39,61406],[40,62552],[40,63175],[40,63796],[40,64034]]))throw Error('neighborhood');
```
