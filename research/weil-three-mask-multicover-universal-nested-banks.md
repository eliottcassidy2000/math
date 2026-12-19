# Any three difference masks admit nested minimum fixed banks

The [pinned wrong-sign bank lattice](https://github.com/eliottcassidy2000/math/blob/5d5ed0bb38a27db9735afdb4a0a1e96a3ae82205/research/gilbreath-pinned-wrong-sign-optimal-bank-upgrade-lattice.md) has optimal banks that cannot be upgraded optimally, but at least one order is optimal at every target. That existence is not a coincidence of its 17 relevant cells.

**General theorem.** For any three masks on a finite set of cells, and any set of unavailable cells known before reading, there is a fixed read order whose prefixes attain minimum size for *every feasible common hit demand* r. Discard cells outside the masks. Let U count available cells in all three. Sort the three pair-only counts as a≤X≤Y, and write s=r−U. The minimum is
```
r                                      if r ≤ U,
U + ceil(3s/2)                         if 0 < s ≤ 2a,
U + 2s − a + max(0,s−X−Y)               if s ≥ 2a and r > U.
```
Singleton counts matter for feasibility (each mask must have at least r available cells), but do not otherwise enter the cost. This is for a common demand and availability specified *before* choosing the order, not an arbitrary past bank or a later deletion of a read.

## Construction and lower bound

Use the common cells first. For r>U one may assume they all occur in an optimum: replace any noncommon cell by a missing common cell, which cannot reduce a mask count. Subtract U from the demands.

Until s=2a, no available cell can serve more than two masks, so ceil(3s/2) is a lower bound. Use one of each pair-type in a fixed three-cell cycle, taking two new types at odd demands and the remaining type at even demands. After s=2a this has used a of each pair-type, and nothing else.

For s≥2a, call the masks joined by the pair of count a the two **leaves**, and call the other mask the center. Take all a leaf-pair cells. Each leaf needs another s−a, best read from a fixed list with its center-pair cells first and its singleton cells after that. Feasibility ensures that both lists are long enough. The count of center marks supplied is min(s−a,X)+min(s−a,Y). It is at least s when s≤X+Y: if neither spoke is exhausted use 2(s−a)≥s, if one is exhausted use its capacity at least a, and if both are exhausted use X+Y. When s>X+Y both spokes are exhausted, so read s−X−Y center singletons.

Any bank needs at least 2s−a cells meeting the leaves, since only the a leaf-pair cells can count twice there. At most X+Y of these cells can meet the center, and hence at least max(0,s−X−Y) further center-only cells are mandatory. This proves sharpness. On the boundary s=2a the two constructions agree. From there both leaf lists and the center-singleton list only grow. Thus choosing those lists once gives the simultaneous optimum, even though a separately chosen minimum at an earlier demand can be incompatible with it.

## The actual Gilbreath bank and a future-upgrade example

Use the three essential masks from [Cauchy's prime-backed reduction](https://github.com/eliottcassidy2000/math/blob/8c114acc1d6a73dd9a6dd61c270fc5eaaf1e71a2/research/cauchy-gilbreath-pinned-wrong-sign-mixed-fault-triangle.md). Here U=2 and (a,X,Y)=(1,1,2), giving the old costs 1,2,4,5,7. The result persists after **any** known forbidden-cell pattern. Replay over all 1,440 availability-count profiles, representing 131,072 physical subsets of the 17 relevant cells, checks both the formula and nesting. For instance, forbidding 5 or 12 raises only the final cost from 7 to 8; forbidding 1 or 8 leaves demands only up to 4, with costs 1,3,4,6.

If a minimum four-cell bank for demand 3 is **already read**, a separate enumeration gives:

| Number of initial banks | Extra for demand 4 | Extra for demand 5 |
|---:|---:|---:|
| 9 | 1 | 3 |
| 2 | 2 | 3 |
| 10 | 2 | 4 |

In all cases at least one shortest demand-4 upgrade preserves the shortest eventual demand-5 completion. But for the two initial banks {1,2,5,8}, {1,2,8,12}, only three of the thirteen shortest demand-4 completions do that. Thus one can plan the tie-break, but should not choose it arbitrarily. The three constraints are realized on actual prime windows, so these fixed-bank costs, for the pinned first-hit task, are unchanged if the tape class is restricted to actual primes.

The [shared witness](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) is now one physical order rather than separate optimal marginals; [exact versus noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) distinguishes a feasible report count from reusable cells; [same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) motivates remembering individual earlier reads. This does not bound the prime-2 wall.

```js
const CAP=[2,1,1,2,1,9,1];
const TYPE=[7,3,5,6,1,2,4];
const CH=[[1,2,1],[1,1],[1,1],[1,2,1],[1,1],[1,9,36,84,126,126,84,36,9,1],[1,1]];
const each=(C,fn)=>{
 const v=[];
 function go(i){if(i===C.length){fn(v.slice());return;}for(let j=0;j<=C[i];j++){v.push(j);go(i+1);v.pop();}}
 go(0);
};
const le=(x,y)=>x.every((u,i)=>u<=y[i]);
const weight=x=>x.reduce((a,b)=>a+b,0);
const demand=x=>Math.min(...[1,2,4].map(a=>x.reduce((s,v,i)=>s+((TYPE[i]&a)?v:0),0)));
function cases(){
 let a=0,b=0,t=0,all=0,witness=null,stats={};
 each(CAP,c=>{
  const dp=Array.from({length:6},()=>[]);
  const minima=[0,Infinity,Infinity,Infinity,Infinity,Infinity];
  each(c,v=>{
    const r=demand(v),k=weight(v);
    for(let s=1;s<=r;s++)if(k<=minima[s]){if(k<minima[s]){dp[s]=[];minima[s]=k;}dp[s].push(v);}
  });
  const top=demand(c), [a0,x,y]=c.slice(1,4).sort((a,b)=>a-b), U=c[0];
  for(let r=1;r<=top;r++){
   const s=r-U,t=r<=U?r:U+(s<=2*a0?Math.ceil(3*s/2):2*s-a0+Math.max(0,s-x-y));
   if(minima[r]!==t)throw Error('wrong formula');
  }
  const chains=top?[dp[1]]:[[]];
  for(let i=2;i<=top;i++)chains.push(dp[i].filter(y=>chains.at(-1).some(x=>le(x,y))));
  const ways=c.reduce((q,u,i)=>q*CH[i][u],1);a++;all+=ways;
  const ok=!top||chains.at(-1).length>0;
  if(ok){b++;t+=ways;}
  if(!ok&&(!witness||weight(c)>weight(witness.c)))witness={c,top,minima,paths:chains.map(x=>x.length),total:dp.map(x=>x.length)};
  const key=top+","+ok;if(!stats[key])stats[key]=[0,0];stats[key][0]++;stats[key][1]+=ways;
 });
 return {a,b,t,all,witness,stats};
}
const out=cases();
if(out.a!==1440||out.b!==1440||out.t!==131072||out.witness)throw Error("availability");
```

The already-read upgrade table can also be checked directly on the labelled cells:

```js
const masks=[[1,2,7,8,9],[1,3,4,5,8,9,12,13,15,17,18,19,20,21],[1,5,7,8,11,12]];
const cells=[...new Set(masks.flat())].sort((a,b)=>a-b);
const bit=x=>1<<cells.indexOf(x),A=masks.map(w=>w.reduce((a,i)=>a|bit(i),0));
const size=new Uint8Array(1<<cells.length),strength=new Uint8Array(size.length);
for(let x=1;x<size.length;x++)size[x]=size[x>>1]+(x&1);
for(let x=1;x<size.length;x++)strength[x]=Math.min(...A.map(a=>size[a&x]));
const items=[...size.keys()].sort((a,b)=>size[a]-size[b]||a-b);
const win=(r,base=0,ban=0)=>{
 let ans=[],n=Infinity;
 for(const x of items){if(size[x]>n)break;if((x&base)!==base||x&ban||strength[x]<r)continue;n=size[x];ans.push(x);}
 return [n,ans];
};
const decode=x=>cells.filter(i=>x&bit(i));
function matrix(){
 const Q={};
 for(const x of win(3)[1]){
   const [m,U]=win(4,x),[n]=win(5,x),v=Math.min(...U.map(y=>win(5,y)[0]));
   const N=U.length,ct=U.filter(y=>win(5,y)[0]===n).length;
   const k=[m-4,n-4,v-n,N,ct].join(",");
   (Q[k]??=[]).push(decode(x));
 }
 return Q;
}
function faults(){
 const F={};
 for(const i of [null,...cells]){
  const b=i===null?0:bit(i),R=[],chain=[];
  for(let r=1;r<=5;r++){const [n,X]=win(r,0,b);if(!X.length)break;R.push(n);chain.push(X);}
  let W=chain[0].map(u=>[u,1]);
  for(const X of chain.slice(1))W=X.map(v=>[v,W.reduce((t,[u,k])=>t+((u&v)===u?k:0),0)]).filter(x=>x[1]);
  const key=R.join(",")+" / "+W.reduce((t,[u,k])=>t+k,0);
  (F[key]??=[]).push(i);
 }
 return F;
}
const Q=matrix(),G={};for(const [u,L] of Object.entries(Q)){const [a,b,c]=u.split(",");if(Number(c)!==0)throw Error("detour");const k=a+","+b;G[k]=(G[k]??0)+L.length;}
if(G["1,3"]!==9||G["2,3"]!==2||G["2,4"]!==10)throw Error("wrong upgrade table");
```
