# The cap-108 near-cover is five-swap rigid

The [35-guard near-cover](https://github.com/eliottcassidy2000/math/blob/1bb10f5e15e48f7fd54478f8f92a14b8c847ea81/research/gilbreath-cap108-35-guard-neighborhood-is-exactly-two-swap-rigid.md) misses slot 181 and previously resisted one or two replacements. It also resists **every three-, four-, or five-guard replacement**, even allowing arbitrary unused-prime singleton guards. Thus a complete 35-guard cover would have to discard at least six of the original guards, counting a change of hole at the same prime as a replacement. This is local rigidity; the global **32–36** bracket is unchanged.

| Original guards discarded | Subsets tested | Residual decision nodes | Complete repairs |
|---:|---:|---:|---:|
| 3 | 6,545 | 29,615 | 0 |
| 4 | 52,360 | 489,900 | 0 |
| 5 | 324,632 | 6,204,773 | 0 |

## Why the residual recursion is exact

After deleting the marked guards, recompute the full union of the retained masks and its uncovered sites. At a pivot uncovered site, a replacement cover must either use an unused-prime hole meeting the pivot and at least one other currently uncovered site, or pay for the pivot alone. In the latter case we may use an arbitrary fresh prime greater than the full word span, so a singleton never competes with any other chosen prime. For all multipoint choices mask out used primes, including retained old guards. The deletion inventory may include the same prime with a new hole, since deleted primes are returned to availability. Choose a pivot with the fewest currently usable multipoint masks to shrink the exact tree. A successful leaf with k remaining slots and at most k uncovered sites can always use fresh singletons; a failed leaf at k=1 has neither that option nor any single mask covering all residual sites. The recursion neither drops overlaps nor treats two holes at one prime as separate guards.

```js
const V=[0,12,24,60,102,151,205,259,265,271], B=[[11,10],[13,1],[17,2],[19,6],[23,15],[29,13],[31,21],[37,7],[41,9],[43,29],[47,43],[53,30],[59,53],[61,43],[67,16],[71,55],[73,51],[79,75],[83,14],[89,71],[97,69],[101,94],[103,56],[107,49],[109,2],[113,34],[131,4],[137,37],[139,117],[151,96],[157,45],[179,31],[191,46],[197,67],[211,39]];
const U=Array.from({length:272},(_,i)=>i).filter(x=>!V.includes(x)&&x%3!==2&&x%5!==3&&x%7!==1);
const prime=p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>=2;};
const masks=[];
for(let p=11;p<=271;p++)if(prime(p))for(let h=0;h<p;h++)if(!V.some(x=>x%p===h)){
 const m=U.reduce((m,x,i)=>x%p===h?m|(1n<<BigInt(i)):m,0n);
 if(m)masks.push([p,h,m]);
}
const F=(1n<<BigInt(U.length))-1n, base=B.map(([p,h])=>masks.find(([q,r])=>p===q&&h===r));
function pop(a){let n=0;for(;a;a&=a-1n)n++;return n;}

const P=[...new Set(masks.map(v=>v[0]))],primeBit=new Map(P.map((p,i)=>[p,1n<<BigInt(i)]));
const allBase=base.reduce((x,[p])=>x|primeBit.get(p),0n);
const relevant=masks.filter(t=>pop(t[2])>=2).map(([p,h,m])=>[p,h,m,primeBit.get(p)]);
const bits=U.map((_,i)=>1n<<BigInt(i)),opts=bits.map(bit=>relevant.filter(x=>x[2]&bit));
const bitID=new Map(bits.map((b,i)=>[b,i]));
let nodes=0;
function cover(need,k,used){
 nodes++;const n=pop(need);
 if(n<=k)return {s:bits.filter(b=>b&need).map(b=>U[bitID.get(b)]),g:[]};
 if(k===0)return null;
 let pick=0n,choose=null;
 for(let x=need;x;x&=x-1n){const b=x&-x,i=bitID.get(b);
 const a=opts[i].filter(t=>!(t[3]&used)&&pop(t[2]&need)>=2);
 if(choose===null||a.length<choose.length){pick=b;choose=a;if(!a.length)break;}}
 if(k===1){const t=choose.find(t=>(t[2]&need)===need);return t?{s:[],g:[t.slice(0,2)]}:null;}
 for(const t of choose.sort((a,b)=>pop(b[2]&need)-pop(a[2]&need))){
 const v=cover(need&~t[2],k-1,used|t[3]);if(v){v.g.push(t.slice(0,2));return v;}}
 const v=cover(need^pick,k-1,used);if(v){v.s.push(U[bitID.get(pick)]);return v;}
 return null;
}
function solve(k){let cases=0,ans=null,c0=nodes;
 function go(i,drop,dropMask,primemask){
  if(drop.length===k){let u=0n;for(let q=0;q<B.length;q++)if(!(dropMask>>BigInt(q)&1n))u|=base[q][2];cases++;
   const v=cover(F^u,k,allBase^primemask);if(v){ans={drop:drop.map(q=>B[q]), ...v};return true;}return false;}
  for(;i<=B.length-k+drop.length;i++){drop.push(i);if(go(i+1,drop,dropMask|1n<<BigInt(i),primemask|primeBit.get(B[i][0])))return true;drop.pop();}
 return false;}
 go(0,[],0n,0n);return {k,cases,nodes:nodes-c0,ans};
}
console.log(solve(3),solve(4),solve(5));
```
The example reuses the [shared-incidence atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) principle: a local move has to carry the actual leftover sites and the unused prime coordinates together. None of these guard counts establishes a consecutive-prime occurrence.