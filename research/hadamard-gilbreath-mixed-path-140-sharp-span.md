# Sharp span 140 for the six-vertex mixed path in the fixed-anchor CRT class

[Hardy's mixed-path 196-span carrier](https://github.com/eliottcassidy2000/math/blob/b8cef818133ffda4231fe749f7846a8b036ed42f/research/hardy-gilbreath-196-span-mixed-path-crt-and-prime-insertion.md) can be compressed to 140. **In the stated class this is sharp, with exactly eight physically distinct minimum templates.** The two charts are mod7 and mod11, with six named vertices along a path, same orientation choice on edges 3 and 5 and reversed on edges 1,2,4. There are five binary slots plus five fixed positions, including an anchor at offset 0; the fixed positions occupy the single complementary class mod7 and each of the five complementary classes mod11 exactly once. All offsets are even, ordered slots are disjoint, and every one of the 32 tapes is prime-tuple admissible. This scope does not claim a minimum with different primes, extra slots, or a moving anchor.

One minimum template is
    0,14,{18,38},42,{48,50},{60,68},98,{122,128},{134,138},140.
It has path-ordered chart vertices (2,1),(3,7),(4,5),(5,2),(1,6),(6,4); edge intervals in path order (122,128),(18,38),(60,68),(134,138),(48,50). The 17-pair one-erasure phase-bank theorem transfers exactly.

## All eight minimum templates

The rows give the path-ordered vertex coordinates V, five choice intervals I in path order, and fixed positions F. Sort physical slots by coordinate to obtain prime tapes.
```
{"i":0,"V":[[2,1],[3,7],[4,5],[5,2],[1,6],[6,4]],"I":[[122,128],[18,38],[60,68],[134,138],[48,50]],"F":[0,14,42,98,140]}
{"i":1,"V":[[2,1],[3,7],[4,5],[6,4],[1,2],[5,6]],"I":[[122,128],[18,38],[48,60],[90,92],[134,138]],"F":[0,14,42,98,140]}
{"i":2,"V":[[2,9],[3,7],[4,5],[5,2],[1,6],[6,4]],"I":[[108,128],[18,38],[60,68],[134,138],[48,50]],"F":[0,14,56,98,140]}
{"i":3,"V":[[3,3],[4,1],[5,10],[2,6],[6,2],[1,4]],"I":[[102,122],[12,32],[54,72],[2,6],[90,92]],"F":[0,42,84,126,140]}
{"i":4,"V":[[4,5],[3,7],[2,9],[5,2],[1,6],[6,4]],"I":[[18,38],[108,128],[68,86],[134,138],[48,50]],"F":[0,14,56,98,140]}
{"i":5,"V":[[5,7],[4,1],[3,3],[1,4],[6,6],[2,2]],"I":[[12,18],[102,122],[80,92],[48,50],[2,6]],"F":[0,42,98,126,140]}
{"i":6,"V":[[5,7],[4,1],[3,3],[2,6],[6,2],[1,4]],"I":[[12,18],[102,122],[72,80],[2,6],[90,92]],"F":[0,42,98,126,140]}
{"i":7,"V":[[5,10],[4,1],[3,3],[2,6],[6,2],[1,4]],"I":[[12,32],[102,122],[72,80],[2,6],[90,92]],"F":[0,42,84,126,140]}
```

## Exhaustive geometric proof

Because 140<2·7·11, a given pair of residues mod7 and mod11 specifies at most one even offset in [0,140]. The anchor requires the six path labels mod7 to be a permutation of 1..6 and the six mod11 labels to be distinct members of 1..10. For each partial path choose its next vertex, locate the literal same/reverse edge interval using CRT, reject overlaps, and track every possible residue-occupancy mask mod3 and mod5 across its binary choices. If any partial choice already occupies all residue classes it cannot be rescued later. Once the path is complete, the fixed positions on remaining complement residues are forced by CRT. Reject collisions with any binary interval and update both occupancy masks. No chart-label or physical-order assumption beyond the stated class is buried in the search. All p>11 are automatically safe since there are only ten primes. The result is 982 edge-valid path assignments before adding fixed sites; eight survive, all reaching 140. The same traversal with bound 138 has zero survivors.

```js
function survey(cap){
let win=[],count=0,flip=[1,1,0,1,0];
let pos=Array.from({length:7},()=>Array(11).fill(-1));
for(let x=2;x<=cap;x+=2)pos[x%7][x%11]=x;
let V=[],I=[];
function merge(S,p,a,b){let R=0n;for(let j=0;j<1<<p;j++)if(S>>BigInt(j)&1n){for(let x of [a,b]){let m=j|1<<(x%p);if(m===(1<<p)-1)return null;R|=1n<<BigInt(m);}}return R;}
let table=Object.fromEntries([3,5].map(p=>[p,new Map()]));
function add(S,p,a,b){let x=a%p,y=b%p;if(x>y)[x,y]=[y,x];let k=(S<<6n)|BigInt(x*8+y);let t=table[p];if(t.has(k))return t.get(k);let r=merge(S,p,x,y);t.set(k,r);return r;}
function dfs(pm,qm,m3,m5){
if(V.length===6){count++;let F=[0];for(let q=1;q<11;q++)if(!(qm>>q&1)){
let x=pos[0][q];if(x<0||I.some(([a,b])=>a<=x&&x<=b))return;F.push(x);m3=add(m3,3,x,x);if(m3===null)return;m5=add(m5,5,x,x);if(m5===null)return;
}win.push({V:V.slice(),I:I.slice(),F:F.sort((a,b)=>a-b)});return;}
for(let p=1;p<7;p++)if(!(pm>>p&1))for(let q=1;q<11;q++)if(!(qm>>q&1)){
if(!V.length){V.push([p,q]);dfs(pm|1<<p,qm|1<<q,m3,m5);V.pop();continue;}
let [u,v]=V.at(-1),f=flip[V.length-1],x=pos[u][f?q:v],y=pos[p][f?v:q];if(x<0||y<0)continue;
let a=Math.min(x,y),b=Math.max(x,y);if(I.some(([c,d])=>!(b<c||d<a)))continue;
let n3=add(m3,3,a,b);if(n3===null)continue;let n5=add(m5,5,a,b);if(n5===null)continue;
V.push([p,q]);I.push([a,b]);dfs(pm|1<<p,qm|1<<q,n3,n5);I.pop();V.pop();
}}
dfs(0,0,2n,2n);
let phys=new Map();for(let w of win){let k=JSON.stringify([w.I.slice().sort((a,b)=>a[0]-b[0]),w.F]);if(!phys.has(k))phys.set(k,w);}
return {count,charts:win.length,physical:phys.size,win:Array.from(phys.values())};
}
let a=survey(140),b=survey(138);if(a.charts!==8||a.physical!==8||a.count!==982||b.physical!==0)throw Error("span census");
console.log(a,b.physical);
```

Three archive transfers: [bounded Pythagorean square-sum section ports](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/square_sum_bounded_section_contacts_20261019.md) suggest fixing an actual section before minimizing its height; [S141 source-preserving metric capacity](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S141.md) separates capacity of the object from the cost of a physical carrier; [S199 physical interpolation](https://github.com/eliottcassidy2000/math/blob/a0752a00b88e84e964476471879621c942f2858a/session199/physical-interpolation/README.md) warns that a free-grid witness need not retain its previous root, and here motivates placing the anchor and complement sites before claiming an attainable span.

Prime-admissible geometry, not an all-tape consecutive-prime theorem.

## Prime scan: five one-insertion witnesses

All eight templates were searched for starts 13≤x<10^9, using an exact segmented odd sieve and a 2310-wheel filter on the actual marked slots. There are 214 designated-prime tape/start pairs (including multiple templates at the same start if applicable). None has zero intervening primes. Five have exactly one intervening prime; trial division checked all 141 integer positions in each. Template numbers and bit masks are zero-based and bits refer to path edge order. The following offsets are the ten designated primes; the last column gives the sole additional prime offset.

| Start | Template | Mask | Designated offsets | Extra |
|---:|---:|---:|---|---:|
|230777081|6|2|0,2,12,42,72,90,98,122,126,140|30|
|265814447|3|9|0,6,12,42,54,84,90,122,126,140|30|
|295780223|2|1|0,14,18,48,56,60,98,128,134,140|90|
|321423341|5|15|0,2,18,42,50,92,98,122,126,140|38|
|398470529|1|0|0,14,18,42,48,90,98,122,134,140|62|

Counts by template: [32,27,23,22,31,27,31,21], minima [2,1,1,1,3,1,1,2]. This improves the available insertion count for the same mixed path geometry from three to one but does not establish an actual consecutive-prime carrier.

Replay below takes T=survey(140).win from the geometry code above.
```js
let T=survey(140).win,N=1000000000,seg=10000000,pr=[];
for(let p=3;p*p<=N+140;p+=2){let yes=true;for(let q of pr){if(q*q>p)break;if(p%q===0){yes=false;break;}}if(yes)pr.push(p)}
let wheel=2310,small=[2,3,5,7,11],good=x=>small.every(p=>x%p),G=new Map();
for(let k=0;k<T.length;k++){let t=T[k],key=t.F.join(",");if(!G.has(key))G.set(key,{F:t.F,ts:[],rs:[]});G.get(key).ts.push([k,t.I]);}
for(let g of G.values())for(let r=1;r<wheel;r+=2)if(g.F.every(x=>good(r+x))&&g.ts.some(([k,I])=>I.every(([a,b])=>good(r+a)||good(r+b))))g.rs.push(r);
let min=Infinity,found=[],total=0,by=Array(8).fill(0),minby=Array(8).fill(99);
for(let lo=1;lo<N;lo+=seg){
 let hi=Math.min(N,lo+seg),D=new Uint8Array(Math.ceil((hi+140-lo)/2));if(lo===1)D[0]=1;
 for(let p of pr){if(p*p>=hi+140)break;let x=Math.max(p*p,Math.ceil(lo/p)*p);if(!(x&1))x+=p;for(;x<hi+140;x+=2*p)D[(x-lo)>>1]=1;}
 for(let g of G.values())for(let r of g.rs){let x=lo+((r-lo)%wheel+wheel)%wheel;x=Math.max(x,13+((r-13)%wheel+wheel)%wheel);for(;x<hi;x+=wheel){
 let i=(x-lo)>>1;if(g.F.some(a=>D[i+(a>>1)]))continue;
 for(let[k,I]of g.ts){if(I.some(([a,b])=>D[i+(a>>1)]&&D[i+(b>>1)]))continue;
 let arr=[0];for(let j=0;j<5;j++){let [a,b]=I[j],aa=!D[i+(a>>1)],bb=!D[i+(b>>1)];arr=[...(aa?arr:[]),...(bb?arr.map(x=>x+(1<<j)):[])];}
 let ex=-10;for(let j=0;j<=70;j++)if(!D[i+j])ex++;
 by[k]+=arr.length;minby[k]=Math.min(minby[k],ex);total+=arr.length;
 if(ex<=min){if(ex<min){min=ex;found=[];}found.push({x,k,arr,ex});}
 }}}}
if(total!==214||min!==1||found.length!==5)throw Error("prime scan");
console.log({by,minby,total,found,min});
```
