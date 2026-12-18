# Composite guard cutoffs for the span-65 pair at spacing 150

At [the minimum ordinary start spacing 150](https://github.com/eliottcassidy2000/math/blob/dab118c2771f3960d0e56b82d4ebf19fb67efd7c/research/littlewood-gilbreath-span65-nearest-partner-and-singular-ratio.md), put the two lists in either order and choose one origin residue at each odd prime up to a cutoff. Demand that no marked site be divisible by any chosen prime and every unmarked site *within either interval* be divisible by at least one chosen prime. Starts are odd so even ordinary sites are already covered by 2. The gaps between intervals are immaterial.

- **Apex 7 then apex 1:** the sharp largest guard prime is **79**. There are 47 sites left after the forced wheel.
- **Apex 1 then apex 7:** the sharp largest guard prime is **73**. There are 56 sites left after the forced wheel.

Thus the order with *fewer* sites to cover nevertheless needs a *larger* guard prime. This contrasts with both the [marked-only singular-series comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/f88d36bf7050e262e571c1a0f2dba47428c8ca46/abstract-concepts/gilbreath-span65-minimum-start-separation.md) and the [conditional interloper rate](https://github.com/eliottcassidy2000/math/blob/55fbb25be5d38aef01c3ad305ca3a0e833167be0/research/heraclitus-gilbreath-span65-consecutive-interloper-penalty.md).

The complete cover progressions have least positive odd representatives and moduli:
- 7 then 1: 1453794265444073861360878449073 (mod 3217644767340672907899084554130).
- 1 then 7: 30372514031947480603687389043 (mod 40729680599249024150621323470).

For large enough starts in those progressions, the guards guarantee compositeness of every intervening unmarked site. They do **not** guarantee that the 16 marked sites are prime. A prime-tuple conjecture applied after the fixed CRT choices would ensure actual prime windows at that spacing.

## Exact cover replay

Use the half-offset coordinates x, so a chosen guard class r mod p means the origin n is −2r mod p. For each p, discard all classes containing a mark. Strip classes forced by a prime with only one legal residue, then view each remaining class as a bit mask. An exhaustive branch picks the most constrained uncovered site or the most constrained unused prime. It tries every compatible class of that prime or every still-usable class covering that site. Classes with identical residual masks are interchangeable for a fixed prime. An empty class can always be replaced by a nonempty legal one when available, since adding cover cannot hurt; a prime with no remaining cover can be dropped. The resulting exclusions take 191 and 202 nodes. Once a prime is used no second class is allowed. The sum of the largest residual class sizes bounds all possible future coverage; replacing one maximum by a candidate's size is a valid further pruning. No statement uses the search on an aborted branch.

```js

const A=[0,2,15,18,29,32,54,65],B=[0,2,14,20,27,33,54,65];
const P=Array.from({length:400},(_,i)=>i+2).filter(n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;});
function setup(a,b){
const D=[...a,...b.map(x=>x+75)],E=Array.from({length:141},(_,x)=>x).filter(x=>(x<=65||x>=75)&&!D.includes(x));
const allow=p=>Array.from({length:p},(_,i)=>i).filter(r=>D.every(x=>x%p!==r));
let W=E.filter(x=>!P.some(p=>p>2&&p<17&&allow(p).length===1&&x%p===allow(p)[0]));
let bank=P.filter(p=>p>2).map(p=>[p,allow(p).map(r=>[r,W.reduce((u,x,i)=>x%p===r?u|1n<<BigInt(i):u,0n)]).filter(pair=>pair[1])]);
const pc=new Uint8Array(65536);for(let i=1;i<65536;i++)pc[i]=pc[i>>1]+(i&1);const size=x=>pc[Number(x&65535n)]+pc[Number(x>>16n&65535n)]+pc[Number(x>>32n&65535n)]+pc[Number(x>>48n)];
return {D,W,bank,size};
}
function cover(order,limit,cap){
const {W,bank,size}=setup(order?B:A,order?A:B);
const arr=bank.filter(([p,l])=>p<=limit&&l.length).map(([p,l])=>[p,l.sort((a,b)=>size(b[1])-size(a[1]))]);
if(arr.length>30)throw Error("limit");
const all=(1n<<BigInt(W.length))-1n, reg=arr.map(([p,l],i)=>l.map(([r,v])=>({p,r,v,i})));
const hits=W.map((_,k)=>reg.flat().filter(o=>o.v&(1n<<BigInt(k))));
const path=[], memo=new Set();let nodes=0,halt=false;
function dfs(m,bits,n){
 if(!m)return true;if(++nodes>cap){halt=true;return false;}
 let capacity=0, live=0n, cv=[];
 for(let i=0;i<arr.length;i++)if(bits>>i&1){let mx=0;for(const o of reg[i]){const t=o.v&m;if(!t)continue;live|=t;mx=Math.max(mx,size(t));}cv[i]=mx;capacity+=mx;}
 if(capacity<n||live!==m)return false;
 const key=m<<30n|BigInt(bits);if(memo.has(key))return false;
 let opts=null,bestScore=Infinity;
 for(let i=0;i<arr.length;i++)if(bits>>i&1){if(!cv[i])return dfs(m,bits^(1<<i),n);const seen=new Set();const os=reg[i].filter(x=>{let a=x.v&m;if(!a||size(a)<cv[i]-(capacity-n)||seen.has(a))return false;seen.add(a);return true;});if(os.length<bestScore){opts=os;bestScore=os.length;}}
 for(let k=0;k<W.length;k++)if(m>>BigInt(k)&1n){
   const o=hits[k].filter(x=>(bits>>x.i&1)&&size(x.v&m)>=cv[x.i]-(capacity-n));
   if(o.length<bestScore){bestScore=o.length;opts=o;if(bestScore<=1)break;}
 }
 opts.sort((a,b)=>size(b.v&m)-size(a.v&m));
 for(const o of opts){const u=o.v&m;path.push([o.p,o.r]);if(dfs(m^u,bits^(1<<o.i),n-size(u)))return true;path.pop();if(halt)return false;}
 memo.add(key);return false;
}
const ok=dfs(all,(1<<arr.length)-1,W.length);
const fixed=bank.filter(([p,l])=>p<17&&!l.length).map(([p])=>[p,Array.from({length:p},(_,i)=>i).find(r=>setup(order?B:A,order?A:B).D.every(x=>x%p!==r))]).filter(x=>x[1]!=null);
return {order,limit,ok,nodes,halt,path:ok?[...fixed,...path]:null};
}
const witnesses=[[[3,1],[5,1],[7,6],[11,6],[13,9],[17,8],[19,3],[23,7],[29,5],[31,14],[37,24],[41,38],[43,35],[47,33],[53,31],[59,1],[61,12],[67,47],[71,57],[73,23],[79,44]],[[3,1],[5,1],[7,1],[11,6],[13,6],[17,12],[19,4],[23,7],[29,9],[31,18],[37,24],[41,5],[43,3],[47,1],[53,9],[59,1],[61,47],[67,35],[71,59],[73,44]]];
for(const [order,cap] of [[0,73],[1,71]]){
 const z=cover(order,cap,2000000);
 if(z.halt||z.ok||z.nodes!==[191,202][order])throw Error(JSON.stringify(z));
 console.log(z);
 const {D,W}=setup(order?B:A,order?A:B);
 const pairs=witnesses[order];
 const E=Array.from({length:141},(_,x)=>x).filter(x=>(x<=65||x>=75)&&!D.includes(x));
 if(!D.every(x=>pairs.every(([p,r])=>x%p!==r))||!E.every(x=>pairs.some(([p,r])=>x%p===r)))throw Error('bad CRT guards');
 console.log(W.length,pairs.at(-1)[0]);
}
```
