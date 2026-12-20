# Twelve pair incidences can be achieved at total span twenty

On the original four-toggle Pascal fixture, [Euler proved](https://github.com/eliottcassidy2000/math/blob/ab172c1eb98b218f367bb31a0f550f95755054fd/research/euler-pascal-seven-attempt-pairwise-incidence-twelve.md) that seven distinct adaptive singleton/pair queries and one wrong report cost at least twelve incidences. [The independent geometric optimum](https://github.com/eliottcassidy2000/math/blob/af0d62a77ec06b7d6ee199354368b1e7493393a8/research/gilbreath-pascal-rise-clock-global-pair-span-sixteen.md) is span sixteen if incidence is not constrained, but quotes span 31 for Euler's incidence-optimal tree. The following explicit tree preserves the sharp **seven attempts and twelve incidences** while reducing the worst total span to **twenty**. These are finite binary seed budgets, not new facts about arithmetic ancestry.

The opening read is the terminal raw site 12. On agreement it goes through the adjacent pairs {1,2}, {2,3}, {3,4}. The first left-to-terminal pair on the all-matching path is {4,12}. A late disagreement uses singleton {1} and then {1,3}; the worst span belongs to this late branch. On a disagreement at the initial terminal read, the next two probes are the short right-hand pairs {11,12} and {10,12}. Both differ on the terminal rival without a long crossing.

```js
const tree=[2048,[3,[6,[12,[2056,[1,[],[5,[],[]]],[3072,[8,[],[]],[]]],[8,[24,[20,[],[]],[]],[]]],[8,[2,[4,[12,[],[]],[]],[]],[]]],[8,[2,[6,[1,[5,[],[]],[]],[]],[]],[]]],[3072,[2560,[8,[2,[5,[1024,[],[]],[]],[]],[]],[]],[]]];
const pop=x=>x?1+pop(x&(x-1)):0;
const P=x=>{let y=0;for(let i=0;i<12;i++)for(let j=i;;j=(j-1)&i){
 y^=(x>>j&1)<<i;if(!j)break;
}return y;};
const span=x=>32-Math.clz32(x)-(31-Math.clz32(x&-x));
let cap=0,inc=0,total=0,trials=0;
for(let x=0;x<4096;x++)if(x===2062||pop(x)<=3)for(let err=0;err<=7;err++){
 let t=tree,n=0,w=0,s=0,g=0,u=new Set(),v=P(x^2062);
 while(t.length){
  const q=t[0];if(pop(q)>2||u.has(q))throw Error([q,x,err]);
  u.add(q);w+=pop(q);s+=span(q);
  const a=(pop(q&v)&1)^(++n===err);g+=a;t=t[1+a];
 }
 if((g<=1)!==(x===2062))throw Error([x,err]);
 cap=Math.max(cap,n);inc=Math.max(inc,w);total=Math.max(total,s);trials++;
}
if(String([cap,inc,total,trials])!=="7,12,20,2400")throw Error("budget");
```
