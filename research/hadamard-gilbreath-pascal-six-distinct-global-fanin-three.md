# Sharp six-attempt fan-in is three when raw site 5 is available

On the original lower-triangular twelve-input Pascal plateau, one silently wrong report can be tolerated by **six distinct adaptive raw XORs**, each with at most **three** coordinates. The bank uses only raw sites **1,2,3,4,5,12**. This tightens [Weil's cap-four tree on five fixed sites](https://github.com/eliottcassidy2000/math/blob/f0f29c2934aac4daf3597d1e14da79a56a9a4f3b/research/weil-gilbreath-six-pools-five-raw-sites-sharp-arity.md) by adding one site. [Euler's full 78-pool lower bound](https://github.com/eliottcassidy2000/math/blob/1daa7d9cf3a75946e19fdb458b0665843b8cbb4a/research/euler-pascal-six-attempts-need-a-three-coordinate-pool.md) excludes fan-in two even using all twelve sites. I independently reran that lower search in the original orientation (6,028,665 recursive visits with a memoized used-pool state and simple fault-budget pruning).

The minimum five-site clean witness is unique (sites 1,2,3,4,12); any universe of five fixed sites that supports a noisy protocol must at least support the clean protocol on its honest path. The same cap-three lower on that five-site universe therefore shows that six fixed locations are necessary for this fan-in/attempt pair. This is about a fixed allowable universe, not the number of different sites read on each individual branch.

In the tree, a mask denotes raw-coordinate XOR; `[mask,yes,no]` means its children for agreement and mismatch with the true reply. Leaf −2 accepts; −1 rejects. A direct independent verifier applies the **lower-triangular** Pascal matrix to each candidate toggle displacement and then pairs it with the query. This avoids confusing the query pullback with the raw displacement. All 2,100 state/error placements pass. Worst-case incidence sum is 14.

```js
const T=[3,[5,[2056,[14,[2048,-2,[2065,-2,-1]],[8,[2054,-2,-1],-1]],[9,[2051,[2060,-2,-1],-1],-1]],[4,[8,[2051,[2060,-2,-1],-1],-1],-1]],[2,[5,[8,[2053,[2058,-2,-1],-1],-1],-1],-1]];
function audit(T){
const A=2062,p=x=>{let k=0;while(x){x&=x-1;k++;}return k}, pull=q=>{let a=0;for(let j=0;j<12;j++)for(let i=0;i<=j;i++)if((i&j)===i&&(q>>i&1))a^=1<<j;return a;};
let runs=0,peak=0,width=0,maxSites=0;
for(let y=0;y<4096;y++)if(y===A||p(y)<=3)for(let f=0;f<=6;f++){let z=T,k=0,span=0,U=new Set(),sites=0;while(Array.isArray(z)){
 const [q,a,b]=z;if(U.has(q)||q&~2079||p(q)>3)throw Error('probe');U.add(q);sites|=q;span+=p(q);width=Math.max(width,p(q));z=((p((()=>{let r=0;for(let i=0;i<12;i++)for(let j=0;j<=i;j++)if((i&j)===j&&((y^A)>>j&1))r^=1<<i;return r;})()&q)&1)^(++k===f))?b:a;
}
if(k>6||z!==(y===A?-2:-1))throw Error(JSON.stringify([y,f]));runs++;peak=Math.max(peak,span);maxSites=Math.max(maxSites,p(sites));
}return {runs,peak,width,maxSites};
}
const a=audit(T);
if(a.runs!==2100||a.peak!==14||a.width!==3||a.maxSites!==6)throw Error('audit');
```

Finite local diagnostic only; no prime adjacency assumption enters the replay.
