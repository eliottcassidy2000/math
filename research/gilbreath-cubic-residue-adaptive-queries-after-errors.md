# Adapt the cubic residue modulus to the replies, not just the first two moments

The [fixed one-error modulus banks](https://github.com/eliottcassidy2000/abstract-structures/blob/384a801ff88ee238d97f9e48ccc0c8d13d20ba22/concepts/guarded-computation/gilbreath-swap-cubic-residue-one-error-frontier.md) choose the whole residue bank before any noisy replies. Here each next modulus can depend on those replies, with the first two moments still trusted. Moduli may repeat, only one residue reply may lie, and cost is the largest modulus used along any branch. The worst fiber gives these **exact** caps:
```
further queries          3    4    5    6    7
normalized square sum  137   19   13   11   11
raw cubic moment       169   23   19   17   13
```
For four reads this lowers the already fiber-specific fixed bank from 33 to 19 after normalization and from 37 to 23 before it. Six adaptive reads attain the smallest feasible normalized cap, 11. Seven attain the smallest feasible raw cap, 13. The lower modulus floors are the indistinguishable differences 2520 and 2310 from the fixed-bank note; feedback cannot distinguish two candidates whose true residues agree at every available modulus.

## Exact game state

After the two trusted moments, the candidates are the possible square sums u at that subset size and address sum. A raw cubic query modulo m is equivalent to u modulo m/gcd(m,72), because the affine offset is known and the variation is a factor 72 times u. A returned raw residue outside the image is known to have used the lie.

Store two disjoint sets: X of candidates that have not used the lie, and Y of candidates that have used it. On a query whose returned residue bucket is R the new state is
```
(X intersect R, (Y intersect R) union (X minus R)).
```
An out-of-image reply gives (empty,X). That state is dominated by any actual transcript successor that contains every member of X with no less remaining lie budget; it may safely be included even when there is no buyable extra bucket. At one remaining read, a nonsingleton with any clean candidate cannot be separated. With no clean candidates one just needs an injective query. At two remaining reads no state with two clean candidates can be won: the first reply can preserve one clean and one spent candidate, or both clean. These deductions, not a static Hamming-distance requirement, price a decision tree.

For three reads the first modulus must already be injective within the fiber, otherwise two clean candidates survive to two reads. Repeating that modulus three times is sufficient. The finite clean census gives 137 and 169. For four through seven reads the recursion below checks upper and lower bounds. Fibers of size 30 do occur. One hard one has first-moment indices (7,517): with four raw reads start at modulus 23, while a normalized winning tree can start at 11 with cap 19. No branch exchanges the named cubic value for a different normalized lift.

## Replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):a,bit=x=>x&&(x&(x-1))===0;
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const J=[15,29,34,47,49,64,66,84,91,96,101,110,117,122];
const F=new Map();
for(let mask=0;mask<1<<14;mask++){
 let c=0,s=0,v=0;
 for(let i=0;i<14;i++)if(mask>>i&1){c++;s+=J[i];v+=J[i]**2;}
 const k=c+":"+s;if(!F.has(k))F.set(k,[]);F.get(k).push(v);
}
const canon=new Map();
for(const a of F.values()){
 if(a.length!==new Set(a).size)throw Error("first three moments collide");
 if(a.length<2)continue;
 const b=a.slice().sort((a,b)=>a-b),c=b.map(x=>x-b[0]).join(),d=b.slice().reverse().map(x=>b.at(-1)-x).join();
 canon.set(c<d?c:d,a);
}
const fibers=[...canon.values()].sort((a,b)=>b.length-a.length);
if(fibers.length!==852)throw Error("fiber count");
function solve(a,M,d,p){
 let L=[];for(let m=2;m<=M;m++){const q=m/gcd(m,p);if(q>1&&!L.some(x=>x[0]===q))L.push([q,m]);}L=L.filter(([q])=>!L.some(([v])=>v!==q&&v%q===0));
 const seen=new Set,A=[];for(const [q,m] of L){const mp=new Map;for(let i=0;i<a.length;i++){const r=a[i]%q;mp.set(r,(mp.get(r)??0)|(1<<i));}const t=[...mp.values()].sort((a,b)=>a-b),s=t.join();if(!seen.has(s))A.push({g:t,m});seen.add(s);}
 let memo=new Map,IC=new Map,nodes=0;
 function injective(z){if(IC.has(z))return IC.get(z);const x=A.some(q=>q.g.every(v=>{const s=v&z;return (s&(s-1))===0;}));IC.set(z,x);return x;}
 function go(x,y,n){const z=x|y;if((z&(z-1))===0)return true;if(!n)return false;if(n===1)return !x&&injective(y);if(n===2&&x&&!bit(x))return false;if(injective(z)&&(!x||n>=3))return true;
  const tag=x+";"+y+";"+n;if(memo.has(tag))return memo.get(tag);nodes++;
  const cand=[], local=new Set;for(const {g,m} of A){const V=g.map(v=>v&z).filter(Boolean).sort((a,b)=>a-b),vkey=V.join();if(local.has(vkey))continue;local.add(vkey);if(V.length<2)continue;
   if(n===3&&V.some(v=>{const r=v&x;return (r&(r-1))!==0;}))continue;
   if(n===2&&x&&V.some(v=>(v&x)&&(v&y)))continue;
   let ok=true,largest=0,branches=[];
   for(const v of V){let a=x&v,b=(x^a)|(y&v);if(n===2&&(!a&&!injective(b)||a&&(a|b)!==a)){ok=false;break;}branches.push([a,b]);largest=Math.max(largest,pop(a)*n*2+pop(b));}
   if(ok){if(n===2){if(!x||injective(x)){memo.set(tag,true);return true;}}
   else cand.push([branches,largest]);}
  }
  cand.sort((a,b)=>a[1]-b[1]);for(const [q] of cand)if(go(0,x,n-1)&&q.every(([a,b])=>go(a,b,n-1))){memo.set(tag,true);return true;}memo.set(tag,false);return false;
 }
 return go((1<<a.length)-1,0,d);
}
for(const [p,d,cap] of [[1,4,19],[1,5,13],[1,6,11],[1,7,11],[72,4,23],[72,5,19],[72,6,17],[72,7,13]]){
 if(fibers.some(a=>!solve(a,cap,d,p))||!fibers.some(a=>!solve(a,cap-1,d,p)))throw Error([p,d,cap]);
}
```

The recursion may discard dominated moduli (larger effective multiples refine their partitions), equal partitions, and a query with a branch that simply repeats the same state. A repeated-state query cannot be essential to a shortest winning tree. This is still a finite synthetic wheel fiber following the [raw-tap distinction](gilbreath-wheel-swap-seam-lifetimes-and-sharp-read-windows.md); it is not a correction guarantee for noisy trusted moments or for the prime array.
