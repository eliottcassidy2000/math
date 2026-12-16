# Exactly 325 fresh CRT centers over the whole optimal distance-192 face

The [347-center optimum](https://github.com/eliottcassidy2000/math/blob/9703ae5c3e4669b470839166f1cd7ab10319671b/research/collatz-mask-584-exact-347-new-centers.md) holds with the original 888-read mask multiset pinned. If the mask counts may move while retaining **888 products and distance 192**, the exact answer is **325 fresh centers**, on each rail, or **397 total** including the 72 forced centers. This answers the question of moving within the optimal face, saving 22 conditions without adding a read or weakening distance. We retain the original marked affine layout and the nonexceptional-prime (one condition per affine center) model. The result is not a universal bound on another layout, on exceptional primes, or on Collatz descent.

## A price that survives changing the mask counts

For an allowed mask a write x_a for its read count, and D_v for the distance at a nonzero input difference v. The 17 cut weights w in the replay total 113. Charge a query four units at masks 3,5,48,72,208,386 and two units at 9,36,260,768; give all other masks zero price. The following bound is checked on all 30 masks:
```
sum_v w_v [a dot v is odd] <= 22 + 4[a=584] + price(a).
```
So any 888-read bank of distance 192 needs read price at least 113·192−22·888−4·72 = 1,872. This uses the finite cap x_584≤72; the earlier [signed certificate](https://github.com/eliottcassidy2000/math/blob/df3e6c7dad273d049e53f6d85cfee9536bba94c1/research/collatz-thirty-wrap-mask-584-forced-radius-cliff.md) supplies the matching demand x_584≥72. Thus the 72 prescribed centers really are compulsory.

They already offer total read price 214 on plus and 216 on minus. A new center offers its combined price across **all** products at that same center. Charge up to four of that price to the center itself, and keep the excess above four as one-use stock. The whole excess stock is 358 on plus and 356 on minus, from 86 centers either way. Then
```
1872 <= 214 + 4n + 358  (plus)
1872 <= 216 + 4n + 356  (minus).
```
Both give n≥325. There is no slack at n=325: every one of the 86 bonus centers is mandatory, no selected center can price below four, and every available positively priced product at the selected or forced centers must be used. This is a necessary condition in any optimum, not just in the supplied witness.

## One read multiset and separate center inventories

The same 30-entry read vector works on both rails; compared to the repeated block, for example, it buys only 72 instead of 96 mask-386 products. The 325 new centers need not have the same normalized coordinates on the two rails. The replay counts literal centers by the complete vector of their stock on the active alphabet, then selects the stated number of each group. Nonactive masks can be ignored for that upper-bound step. The lower bound prices the full palette. The selected stock contains at least the target number for each individual mask, and all 1,023 differences have distance at least 192. Since the arithmetic product sets for different masks are disjoint, each counted product is read only once.

Factor all selected products using one suitable prime per occupied affine center by the [established grouped CRT lift](https://github.com/eliottcassidy2000/math/blob/d4f61c71be68b98985ef3aad3f36d821d2497830/research/collatz-mask-584-forced-centers-cross-mask-reuse.md). This makes the code literal on infinitely many simultaneous roots on both actual merger rails while preserving all offsets. It does not promise a square-root crop.

## Integer replay

No optimization is performed here. The small cut and group certificates verify both bounds on the literal-center census.

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const A=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768];
const X=[34,24,48,0,62,14,34,24,0,0,0,96,72,0,24,0,24,24,24,72,0,14,0,34,72,0,24,24,72,72];
const weights=[[1,12],[2,4],[4,9],[8,8],[16,5],[32,14],[64,7],[128,14],[146,7],[256,8],[383,3],[512,11],[520,2],[778,2],[779,5],[783,1],[957,1]];
const prices=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const common=[["1:27,3:1,8:1,9:1,257:1",2],["1:26,3:1,5:1,9:1,257:1",2],["1:26,3:1,5:1,8:1,9:1,257:1",2],["1:13,5:1,257:1",1],["1:8,3:1,9:1",6],["1:8,3:1,8:1,9:1",6],["1:5,2:5,8:5,36:2,48:1,72:1,80:2,96:1,256:6,258:1",1],["1:3,2:11,3:1,8:2,10:1,256:2,386:1,530:1",1],["1:2,2:1,36:1,72:1,256:18,257:1,260:1,386:1",1],["1:2,2:2,8:9,9:1,10:1,72:1,256:2",1],["1:2,2:2,8:22,9:1,10:1,72:1,256:2",1],["1:1,2:1,5:1,36:2,260:1",2],["1:1,2:1,5:1,8:1,36:2,260:1",3],["256:16,257:1,260:1,386:1,768:2",2],["128:7,144:2,208:1,256:16,257:1,260:1,386:1,768:2",1],["3:1",22],["2:11,3:1,10:1,386:1",1],["2:11,3:1,8:2,10:1,386:1,530:1",3],["2:11,3:1,10:1,48:1,80:1,128:7,144:2,208:1,386:1,530:1",1],["2:11,3:1,10:1,386:1,530:1",1],["5:1,36:2,260:1",5],["5:1",45],["5:1,36:2,48:1,96:1,260:1",1],["8:10,9:1,72:1",1],["8:22,9:1,10:1,72:1",3],["8:9,9:1,10:1,72:1",1],["1:1,2:2,48:1,80:1,128:7,144:2,208:1,256:2,386:1,530:1",1],["2:5,386:1",1],["2:2,10:1,48:1,80:2",1],["2:2,8:2,10:1,48:1,80:1,144:2,208:1,530:1",1],["2:2,8:2,10:1,48:1,80:2",1],["2:2,386:1",1],["2:2,48:1,80:1,128:7,144:2,208:1,386:1,530:1",1],["48:1,80:1,144:2,208:1,530:1",3],["2:1,386:1",17],["2:1,80:1,128:7,144:2,208:1,386:1",2],["2:1,256:2,386:1",8],["2:1,80:1,128:7,144:2,208:1,256:2,386:1",1],["10:1,80:1,208:1",2],["8:2,10:1,80:1,208:1",1],["48:1,80:2",1],["48:1,80:1,144:2,208:1",1],["2:1,48:1",11],["2:1,8:1,36:2",5],["2:1,36:2",5],["2:1,8:1,36:2,48:1,96:1",1],["2:1,36:2,48:1,96:1",1],["128:7,144:2,208:1,256:2,386:1",1],["386:1",10],["128:7,144:2,208:1,386:1",4],["256:4,386:1,768:2",5],["36:2,260:1",10],["36:2,48:1,96:1,260:1",1],["36:2",1],["36:2,48:1,96:1",2],["8:5,72:1",4],["8:2,72:1",9],["72:1,80:1,96:1,208:1",1],["144:2,208:1,768:2",1],["768:2",3]];
const extra=[[["1:6,2:2,8:2,36:2,72:1,256:18,257:1,260:1,386:1",1],["36:1,260:1",3],["36:1,96:1,260:1",2],["48:1",35],["48:1,96:1",7],["80:1,208:1",27],["80:1,144:2,208:1",5],["144:2,208:1",10],["144:2,208:1,256:2",1]],[["1:2,2:2,8:2,36:2,72:1,256:6,386:1",1],["36:1,260:1",5],["48:1",33],["48:1,96:1",9],["80:1,208:1",7],["208:1",36]]];
const pop=x=>x.toString(2).replace(/0/g,"").length;
const dot=(a,b)=>pop(a&b)%2;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const inactive=new Set([4,16,18,32,64]);
const cost=a=>prices.get(a)??0;
if(weights.reduce((t,[v,w])=>t+w,0)!==113||
   A.some(a=>weights.reduce((t,[v,w])=>t+w*dot(a,v),0)>22+4*Number(a===584)+cost(a)))
 throw Error("cut certificate");
if(X.reduce((t,x)=>t+x,0)!==888||
   Math.min(...Array.from({length:1023},(_,i)=>A.reduce((t,a,j)=>t+X[j]*dot(a,i+1),0)))!==192)
 throw Error("code distance");
for(let neg=0;neg<=1;neg++){
 const M=neg?1536*242*2000-373421865-12:373421865;
 const m=Z.map(([a,b,d])=>(a*M+(neg?12*(a-b)-d:d))/b);
 if(m.some(n=>n%1536!==(neg?1227:297)))throw Error("root");
 const G=new Map();
 for(let i=0;i<10;i++)for(let j=1;j<=30;j++)for(let P=j*m[i];P<j*(m[i]+12)&&P<31*M;P++){
  const n=j*Z[i][0]*242/Z[i][1],old=G.get(P)??[0,n];
  if(old[1]!==n)throw Error("different slopes overlap");
  old[0]|=1<<i;G.set(P,old);
 }
 const anchor=new Set([...G].filter(([P,[mask]])=>mask===584).map(([P])=>P));
 if(anchor.size!==72||JSON.stringify([...new Set([...G.values()].map(z=>z[0]))].sort((x,y)=>x-y))!==JSON.stringify(A))
  throw Error("forced stock or alphabet");
 const groups=new Map(), base=new Map();
 for(const [P,[mask,n]] of G){
  if(anchor.has(P*4752/n))base.set(mask,(base.get(mask)??0)+1);
  else {
   const g=gcd(P,n),key=[P/g,n/g].join("/"),r=groups.get(key)??new Map();
   r.set(mask,(r.get(mask)??0)+1);groups.set(key,r);
  }
 }
 let seeded=0, bonus=0,bonusCount=0;
 for(const [a,k] of base)seeded+=cost(a)*k;
 const Type=new Map();
 for(const r of groups.values()){
  const c=[...r].reduce((t,[a,k])=>t+cost(a)*k,0);
  bonus+=Math.max(0,c-4);bonusCount+=Number(c>4);
  const key=[...r].filter(([a])=>!inactive.has(a)).sort((a,b)=>a[0]-b[0]).map(z=>z.join(":")).join(",");
  Type.set(key,(Type.get(key)??0)+1);
 }
 const need=192*113-22*888-4*72;
 if(need!==1872||seeded!==(neg?216:214)||bonus!==(neg?356:358)||bonusCount!==86||
    need-seeded-bonus!==4*325)throw Error("stock dual");
 let n=0; const seq=common.concat(extra[neg]);
 for(const [t,k] of seq){
  if(k>(Type.get(t)??0))throw Error("group inventory");
  Type.set(t,Type.get(t)-k);n+=k;
  for(const [a,v] of t.split(",").map(x=>x.split(":").map(Number)))base.set(a,(base.get(a)??0)+v*k);
 }
 if(n!==325||A.some((a,i)=>X[i]>(base.get(a)??0)))throw Error("cover witness");
}
```

Archive transfers: [one weighted quartic trace](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) separates the number of CRT conditions from the number of logical observations; [rooted Burnside counts](https://github.com/eliottcassidy2000/math/commit/a1e827f618dd6850052af16d097fe3044eed9bb3) suggest compressing by type while retaining multiplicity; [prime-ending currents](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) suggest tracking a joint price rather than treating every direction separately.
