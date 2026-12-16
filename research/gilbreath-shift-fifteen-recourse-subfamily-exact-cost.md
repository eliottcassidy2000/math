# Exactly how many CRT classes need to remain available after an erasure?

The [four-class post-erasure result](https://github.com/eliottcassidy2000/math/blob/ac3a47f23a4947e87d44cfc9c188089b871b1ae6/research/gilbreath-shift-fifteen-post-erasure-class-choice.md) compares keeping all four completions with protecting them all simultaneously. A sharper design question is how much of the choice is actually useful: choose a subfamily of size k *before* assigning the common reserve, then choose one surviving class from that subfamily *after* observing the erased odd-prime labels. The exact smallest extra bank among the 15 subfamilies of this core is:

| available classes k | r=1 | r=2 | r=3 | r=4 | r=5 | r=6 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
|1|103|248|404|563|724|885|
|2|102|243|399|558|719|880|
|3|101|243|397|556|717|878|
|4|101|243|397|555|715|876|

In particular, with two erased buckets two choices already attain the optimum 243. With three losses, **three choices suffice** for the full four-class optimum 397 (cap 2957); use classes 1, 2, 4 in the original display order. The fourth class first makes a strict improvement at four losses in this range, and there the four-class cap is 4259. These numbers optimize over the four completions of this specific core, not over all sharp cap-109 classes.

For any subfamily, the failure test is the smallest union of the original prime labels associated with one failing site per selected class, plus the corresponding reserve labels. Recompute the set of variable sites with that subfamily. Those sites remain a subset of the ten original variable sites, so their reserve labels are disjoint. All other sites use the identical original label set within the subfamily. The exact tuple criterion becomes constraints on the sums of reserve multiplicities over each support. Keeping only inclusion-minimal constraints of at least as much severity is lossless. For any integer demand profile, use the same maximum prime-labelled capacitated matching on the ten double-hit labels, then fill singletons. The lower bound counts the actual shared labels, not separate backups assigned independently to the classes. The replay checks witnesses covering every tuple. This is a divisibility and fault-budget result, not simultaneous primality of the ten endpoints.

```js
const starts=["276717310961387024036924669692583592489540343","115744111070402560080508270757486291531965543","180114633706432652547716264530048736325885553","105444218720505187697860336410884988326952133"],E=[0,15,32,54,77,92,125,140,155,170],X=Array.from({length:169},(_,j)=>j+1).filter(x=>!E.includes(x));
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,k)=>k+2).every(d=>p%d);
const P=Array.from({length:107},(_,i)=>i+3).filter(prime),Q=Array.from({length:60},(_,i)=>i+110).filter(prime);
const legal=(p,x)=>E.every(y=>(x-y)%p);function price(sel){const pop0=n=>{let c=0;for(;n;n&=n-1)c++;return c;};
const B=starts.filter((_,i)=>sel>>i&1).map(y=>X.map(x=>P.reduce((b,p,i)=>b|((BigInt(y)+2n*BigInt(x))%BigInt(p)===0n?1<<i:0),0)));
const d=X.map((_,i)=>pop0(B[0][i]));const W=X.map((x,i)=>[x,B.map(row=>row[i])]).filter(([x,a])=>a.some(b=>b!==a[0]));
const N=W.length,pop=n=>{let c=0;for(;n;n&=n-1)c++;return c;};
const T=new Map();
function tuples(i,I,b){if(i===B.length){T.set(I,Math.min(T.get(I)??29,pop(b)));return;}for(let j=0;j<N;j++)tuples(i+1,I|1<<j,b|W[j][1][i]);}tuples(0,0,0);const T0=[...T].filter(([I,b])=>![...T].some(([J,c])=>J!==I&&(J&I)===J&&c<=b));

function optimize(r){
 const L= W.map(([x,a],i)=>[x,Math.max(0,r+1-T.get(1<<i)),Math.max(0,r+1-Math.min(...a.map(pop)))]);
 const sites=new Map(L.map(([x],i)=>[x,i]));
 const needs=X.map((x,i)=>sites.has(x)?0:Math.max(0,r+1-d[i])),base=needs.reduce((a,b)=>a+b,0),a=[];
 const Pairs=Q.map(p=>[p,X.flatMap((x,i)=>X.includes(x+p)&&legal(p,x)?[[i,X.indexOf(x+p)]]:[])]).sort((a,b)=>a[1].length-b[1].length);
 let best=Infinity,result=null,baseFloor=Infinity,states=0;
 function save(need){
  const A=Pairs.map(([p,L])=>[p,L.filter(([i,j])=>need[i]&&need[j])]).sort((a,b)=>a[1].length-b[1].length);
  let b=[];
  function go(j,L){
   if(L.length+A.length-j<=b.length)return;
   if(j===A.length){b=L.slice();return;}
   const [p,L0]=A[j];for(const [i,k] of L0)if(need[i]&&need[k]){need[i]--;need[k]--;L.push([p,i,k]);go(j+1,L);L.pop();need[i]++;need[k]++;if(b.length===A.length)return;}go(j+1,L);
  }
  go(0,[]);return b;
 }
 function visit(j,n){
  if(n+base-Q.length>=best)return;
  if(j<N){for(let v=L[j][1];v<=L[j][2];v++){a.push(v);visit(j+1,n+v);a.pop();}return;}
  if(T0.some(([I,b])=>b+a.reduce((s,v,k)=>s+((I>>k&1)?v:0),0)<r+1))return;
  states++;
  const need=needs.slice(); for(const [k,i] of sites)need[X.indexOf(k)]=a[i];
  const pairs=save(need),cost=base+n-pairs.length;
  if(cost<best){best=cost;result={a:a.slice(),base,total:base+n,pairs:pairs.map(([p,i,j])=>[p,X[i],X[j]])};}
 }
 visit(0,0);
 const left=needs.slice();for(const [x,i] of sites)left[X.indexOf(x)]=result.a[i];
 const bank=result.pairs.map(([p,x,y])=>{left[X.indexOf(x)]--;left[X.indexOf(y)]--;return [p,x];});
 for(const p of Q.filter(p=>!bank.some(([q])=>q===p))){
   const i=X.findIndex((x,i)=>left[i]&&legal(p,x));if(i<0)throw Error('missing singleton');
   left[i]--;bank.push([p,X[i]]);
 }
 let p=170;
 for(const [i,x] of X.entries())for(let j=0;j<left[i];j++){while(!prime(++p)){} bank.push([p,x]);}

 const AA=X.map(x=>bank.filter(([p,y])=>(x-y)%p===0).length);
 if(new Set(bank.map(([p])=>p)).size!==bank.length || bank.some(([p,y])=>p<=109||!prime(p)||!legal(p,y)))throw Error('illegal bank');
 if(bank.some(([p,y])=>W.filter(([x])=>(x-y)%p===0).length>1))throw Error('variable double');
 if(X.some((x,i)=>!sites.has(x)&&AA[i]+d[i]<=r))throw Error('fixed site failed');
 for(const [I,b] of T)if(b+W.reduce((s,[x],k)=>s+((I>>k&1)?AA[X.indexOf(x)]:0),0)<=r)throw Error('family can be killed');
 if(bank.length!==best)throw Error('budget');
 return {r,best,result,cap:p,states};
}

return optimize;}
const counts=[];for(let k=1;k<=4;k++){const row=[];for(let r=1;r<=6;r++){let best=Infinity;for(let sel=1;sel<16;sel++)if(sel.toString(2).replace(/0/g,'').length===k)best=Math.min(best,price(sel)(r).best);row.push(best);}counts.push(row);}
if(JSON.stringify(counts)!=='[[103,248,404,563,724,885],[102,243,399,558,719,880],[101,243,397,556,717,878],[101,243,397,555,715,876]]')throw Error('recourse profile');
const win=price(15)(4),three=price(11)(3);if(win.cap!==4259||three.cap!==2957)throw Error('cap');
```
