# The sharp shift-15 flag profiles have only pairwise failure obstructions

In the [four-class storage frontier](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md), at most four prime buckets are lost and the selector only needs to name a surviving class. A pairwise Hamming argument is not valid for an arbitrary selector: several individually compatible loss worlds can kill all choices only jointly. In **all eleven feasible count profiles at reserve budgets 561 and 562**, however, every inclusion-minimal collection of worlds killing all four classes is **a pair**. Thus no three- or four-world radius condition remains for these particular banks, even after conditioning on an arbitrary prefix of noisy replies. This extends the [two-rival check at the depth-six profile](https://github.com/eliottcassidy2000/math/blob/add54c75c7f6fc5643f43787a1ccfb4b72ab668f/research/gilbreath-centered-two-rival-false-flags-closed-form.md) to the whole optimized set of profiles.

This also gives a physical fixed-bank census at two wrong flags. Count separately the distinct queries in each shared truth column; one may not reread any physical label.

| Profile | Minimum fixed reads | Distinct optimal physical banks once the label assignments are fixed | Queried in every optimum |
|---|---:|---:|---|
| 561, first profile | 12 | 90 | 41, both reserves at site 37, all three at site 64 |
| 561, second profile | 11 | 24 | 5 and all six reserves at sites 64 and 70 |
| 562, depth-six profile | 6 | 8 | 5 and all three reserves at site 64 |

The counts do not multiply over different assignments of the reserve primes. The sites and both 561 profiles are in the published frontier's order.

## Exact read criterion after any report

After a prefix, two worlds with remaining error allowances r and s share some suffix report if and only if their Hamming distance on the selected suffix is at most r+s. This is exact because one can split the differing coordinates between the two worlds; coordinates where they agree can be reported truthfully. As every minimal failure is a pair here, a suffix is safe precisely when it beats r+s on each live conflict edge. This yields small integer multicover conditions for fixed banks and for each branch of [the two-batch problem](https://github.com/eliottcassidy2000/math/blob/476dfa12e2373ecd7c172fb4a274d9635e0fd790/research/gilbreath-shift-fifteen-two-round-flag-frontier.md), without enumerating binary Hamming balls.

For example, order the seven column types of the better 561 profile by representative 3, 5, 11, 17, 41, site 64, site 70, and write their selected counts as x₀,…,x₆. The conflicting pairs require these five sums to be at least five:
```
x₁+x₂+x₆,   x₁+x₂+x₅,   x₅+x₆,   x₀+x₁+x₃+x₅,   x₄+x₆.
```
Combining the first two with the last two implies the total is at least 10 + (5−min(x₅,x₆)) − x₁. Since x₁≤1 and x₅,x₆≤3, equality at 11 forces x₅=x₆=3, x₁=x₂=1, x₄=2 and x₀+x₃=1. It gives 2·3·(1+3)=24 physically distinct banks. In the first 561 profile, the corresponding minimum forces two each of the first-world and site-70 columns, all three each of the 41/site-37 and site-64 columns, and two reads from the five labels left across the two eligible types. It gives binom(3,2)²·binom(5,2)=90.

None of this is a condition for the endpoints themselves to be prime. It checks the noisy selector on the four pinned CRT classes.

## Replay

```js
const starts=["276717310961387024036924669692583592489540343","115744111070402560080508270757486291531965543","180114633706432652547716264530048736325885553","105444218720505187697860336410884988326952133"],E=[0,15,32,54,77,92,125,140,155,170],X=Array.from({length:169},(_,j)=>j+1).filter(x=>!E.includes(x));
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,k)=>k+2).every(d=>p%d);
const P=Array.from({length:107},(_,i)=>i+3).filter(prime),Q=Array.from({length:60},(_,i)=>i+110).filter(prime);
const D=starts.map(y=>X.map(x=>P.filter(p=>(BigInt(y)+2n*BigInt(x))%BigInt(p)===0n).length));
const d=X.map((x,i)=>Math.min(...D.map(row=>row[i])));
if([1,2,3,4,5].map(i=>d.filter(x=>x===i).length).join()!=='112,36,9,2,2')throw Error('bad minimum');
const legal=(p,x)=>E.every(y=>(x-y)%p);

const B=starts.map(y=>X.map(x=>P.reduce((b,p,i)=>b|((BigInt(y)+2n*BigInt(x))%BigInt(p)===0n?1<<i:0),0)));
const W=X.map((x,i)=>[x,B.map(row=>row[i])]).filter(([x,a])=>a.some(b=>b!==a[0]));

function model(a){
 const V=W.map(([x,b])=>[x,b.map(m=>P.filter((_,i)=>(m>>i)&1))]);
 const supp=[0,1,2,3].map(i=>V.map(([x,b],j)=>[...b[i],...Array.from({length:a[j]},(_,k)=>10000+100*j+k)].sort((u,v)=>u-v)).filter(S=>S.length<=4));
 const worlds=[...new Map(supp.flat().map(S=>[S.join(),S])).values()];
 const fail=worlds.map(S=>supp.reduce((b,ss,i)=>b|(ss.some(T=>T.join()===S.join())?1<<i:0),0));
 const labels=[...new Set(worlds.flat())].sort((a,b)=>a-b),all=(1<<worlds.length)-1,G=new Map();
 for(const q of labels){const mask=worlds.reduce((m,S,i)=>m|(S.includes(q)?1<<i:0),0);if(mask===all||mask===0)continue;if(!G.has(mask))G.set(mask,[]);G.get(mask).push(q);}
 return {worlds,fail,groups:[...G],all};
}

const profiles=[[1,0,2,2,3,3,4,4,4,2],[1,0,2,2,3,3,4,4,4,3],[1,0,2,2,3,4,4,4,4,2],[1,0,2,2,4,3,4,4,4,2],[1,0,3,2,3,3,4,4,4,2],[2,0,2,1,3,3,4,4,4,2],[2,0,2,1,3,3,4,4,4,3],[2,0,2,1,3,4,4,4,4,2],[2,0,2,1,4,3,4,4,4,2],[2,0,2,2,3,3,4,4,4,2],[2,0,3,1,3,3,4,4,4,2]];
function countBanks(a){
 const {groups,fail}=model(a), S=groups.map(g=>g[1].length), pairs=[];
 for(let i=0;i<fail.length;i++)for(let j=0;j<i;j++)if((fail[i]|fail[j])===15)pairs.push([i,j]);
 const H=pairs.map(([i,j])=>groups.map(([z])=>((z>>i)^(z>>j))&1));
 const F=Array(S.length).fill(0), all=[];
 function pick(j,n){if(j===S.length){if(H.every(h=>h.reduce((a,b,i)=>a+b*F[i],0)>=5))all.push([n,F.slice()]);return;}for(let k=0;k<=S[j];k++){F[j]=k;pick(j+1,n+k);}}
 pick(0,0);const best=Math.min(...all.map(x=>x[0])),w=all.filter(x=>x[0]===best).map(x=>x[1]),bin=(n,k)=>Array.from({length:k},(_,i)=>i).reduce((a,i)=>a*(n-i)/(i+1),1);
 return {groups,H,best,w,named:w.reduce((s,F)=>s+F.reduce((a,b,i)=>a*bin(S[i],b),1),0),forced:w.length?groups.filter((_,i)=>w.every(F=>F[i]===S[i])).flatMap(g=>g[1]):[]};
}
for(const a of profiles){
 const {fail}=model(a),C=Array.from({length:1<<fail.length},(_,s)=>fail.reduce((b,v,i)=>b|(s>>i&1?v:0),0));
 for(let s=1;s<C.length;s++)if(C[s]===15&&fail.every((_,i)=>!(s>>i&1)||C[s^(1<<i)]!==15)
    &&(s&(s-1))!== (s&-s? (s&(s-1)) & -(s&(s-1)):0))throw Error("nonpair obstruction");
}
for(const [i,d,n,forced] of [[0,12,90,[41,10200,10201,10400,10401,10402]],[5,11,24,[5,10400,10401,10402,10500,10501,10502]],[7,6,8,[5,10400,10401,10402]]]){
 const r=countBanks(profiles[i]);if(r.best!==d||r.named!==n||r.forced.join()!==forced.join())throw Error("fixed census");
}

```
