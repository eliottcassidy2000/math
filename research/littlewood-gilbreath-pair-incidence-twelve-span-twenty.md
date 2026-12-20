# At twelve pair incidences the exact total span is twenty

On the original four-toggle Pascal fixture, [Euler proved](https://github.com/eliottcassidy2000/math/blob/ab172c1eb98b218f367bb31a0f550f95755054fd/research/euler-pascal-seven-attempt-pairwise-incidence-twelve.md) that seven distinct adaptive singleton/pair queries and one wrong report cost at least twelve incidences. [The independent geometric optimum](https://github.com/eliottcassidy2000/math/blob/af0d62a77ec06b7d6ee199354368b1e7493393a8/research/gilbreath-pascal-rise-clock-global-pair-span-sixteen.md) is span sixteen if incidence is not constrained, but quotes span 31 for Euler's incidence-optimal tree. The following explicit tree preserves the sharp **seven attempts and twelve incidences** while reducing the worst total span to **twenty**, which is sharp under those two budgets. These are finite binary seed budgets, not new facts about arithmetic ancestry.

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

## Span nineteen is impossible under the same budgets

The bad sets z,o are the alternatives using zero or one lie so far. The reference has g lies left; its truthful normalized answer is zero. With g=0, only a matching continuation needs work; a differing report certifies the tape is bad. The remaining probes on that matching path can be reordered, so choose a surviving bad word and try only probes that catch it first. A grade-zero rival must be hit twice, and a grade-one rival once. With g=1 both branches must be checked and no reordering is assumed. Probes that hit none of the surviving bad words can be skipped: their truthful zero answer leaves the state unchanged and no useful physical mask is consumed.

Here is the lower replay, using the same pop, P, and span defined above. The root at span nineteen exhausts 614,335 states.
```js
const B=Array.from({length:4096},(_,x)=>x).filter(x=>pop(x)<=3).map(x=>P(x^2062));
const bits=B.map((_,i)=>1n<<BigInt(i)), all=(1n<<299n)-1n;
const Q=Array.from({length:4095},(_,i)=>i+1).filter(x=>pop(x)<=2)
 .map(x=>({x,w:pop(x),s:span(x)})).sort((a,b)=>a.s-b.s||a.x-b.x);
Q.forEach((q,i)=>{
 q.u=1n<<BigInt(i);
 q.h=B.reduce((s,y,j)=>s|(pop(q.x&y)&1?bits[j]:0n),0n);
});
const dead=new Set();
function solve(z,o,g,u,d,w,s){
 if(!(z|o))return true;
 const rem=Math.min(d,w,s);
 if(rem<1+g||(z&&rem<2+g))return false;
 const K=[z,o,g,u,d,w,s].join();
 if(dead.has(K))return false;
 let A=Q.filter(q=>q.s<=s&&q.w<=w&&!(q.u&u)&&(q.h&(z|o)));
 if(!g){
  let target=null;
  for(let j=0;j<299;j++)if((z|o)&bits[j]){
   const L=A.filter(q=>q.h&bits[j]);
   if(L.length<((z&bits[j])?2:1)){dead.add(K);return false;}
   if(!target||target.length>L.length)target=L;
   if(target.length<=1)break;
  }
  A=target??[];
 }
 for(const q of A){
  const v=u|q.u;
  if(solve(z&~q.h,(o&~q.h)|(z&q.h),g,v,d-1,w-q.w,s-q.s)&&
   (!g||solve(z&q.h,(o&q.h)|(z&~q.h),0,v,d-1,w-q.w,s-q.s)))return true;
 }
 dead.add(K);return false;
}
if(solve(all,0n,1,0n,7,12,19)||dead.size!==614335)throw Error("lower");
```
