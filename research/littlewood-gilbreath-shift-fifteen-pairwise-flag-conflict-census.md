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

## Minimum menu size for a two-batch reader at both sharp prime caps

The optimum at 561 reserves asks nine flags on any path but must offer **at least eleven different flags across its decision tree**: otherwise simply reading its entire menu at once would beat the fixed lower bound. Eleven suffices without raising either sharp prime cap, 4297 stored and [197 queried](https://github.com/eliottcassidy2000/math/blob/09d5b209722abb66c76a112fadeb6e5d27a34be4/research/heraclitus_gilbreath_561_reserve_nine_read_exact_label_cap.md).

Use the double-hit prime 113 at 46 and 159, and 127 at 37 and 164, with the matching below. Put 173,179,181 at site 70 and 191,193,197 at site 64. Every minimum menu through 197 in this assignment consists of those six guards, plus 5, 41, 127, one of {3,17}, and one of {11,113}. Each of those **four eleven-flag menus** admits a two-batch policy of depth nine. On the full readable set, exactly **42 named first batches** can achieve that depth: the three site-70 flags, optionally 5, optionally one of 11 and 113, and any subset of size at most two of the site-64 flags. Each individual minimum menu retains **28** openings. This refines the [grouped opening census](https://github.com/eliottcassidy2000/math/blob/622cee7f2c104a8336857b61d84dce06bfe6e02c/research/gilbreath-shift-fifteen-561-reserve-two-batch-optimal.md) and shows exactly what can be shared without rereading a flag.

```js
function batches(model,total,e){
 const {worlds,fail,groups}=model, n=worlds.length,M=groups.map(x=>x[0]),A=groups.map(x=>x[1].length), L=M.length;
 const full=1<<n, C=Array.from({length:full},(_,s)=>fail.reduce((b,v,i)=>b|(s>>i&1?v:0),0)), bad=[];
 for(let s=1;s<full;s++)if(C[s]===15&&fail.every((_,i)=>!(s>>i&1)||C[s^(1<<i)]!==15)){
  const g=Array.from({length:n},(_,i)=>i).filter(i=>s>>i&1);if(g.length!==2)throw Error('not pair reducible');bad.push(g);
 }
 const S=bad.map(([i,j])=>M.map((b,k)=>((b>>i)^(b>>j))&1?k:-1).filter(k=>k>=0));
 function suffix(R,need,k){
  const u=need.map((v,i)=>[v,S[i]]).filter(([v])=>v>0);
  function go(R,need,k,memo){
   if(need.every(x=>x<=0))return true;if(!k)return false;
   const key=R.join('')+':'+need.join();if(memo.has(key))return false;memo.add(key);
   let b=-1,s=Infinity;for(let i=0;i<u.length;i++)if(need[i]>0){const a=u[i][1].reduce((z,j)=>z+R[j],0);if(a<need[i]||need[i]>k)return false; if(a/need[i]<s){b=i;s=a/need[i];}}
   for(const j of u[b][1])if(R[j]){
    R[j]--;const next=need.map((x,i)=>Math.max(0,x-(u[i][1].includes(j)?1:0)));
    const ok=go(R,next,k-1,memo);R[j]++;
    if(ok)return true;
   }
   return false;
  }
  return go(R,u.map(x=>x[0]),k,new Set());
 }
 const starts=[],byOpening=new Map(), Z=Array(L).fill(0);
 function test(f,t){
  const R=A.map((x,i)=>x-f[i]), slots=f.flatMap((x,i)=>Array(x).fill(i)), worldsW=worlds.map((_,j)=>slots.reduce((z,i,k)=>z|((M[i]>>j&1)<<k),0));
  const badprefix=new Map(), C0=new Int8Array(n);
  for(let w=0;w<1<<t;w++){
   for(let i=0;i<n;i++){
    let h=0,x=w^worldsW[i];while(x){x&=x-1;h++;}
    C0[i]=h;
   }
   let v=0;for(let i=0;i<n;i++)if(C0[i]<=e)v|=1<<i;
   if(C[v]!==15)continue;
   const need=bad.map(([i,j])=>C0[i]<=e&&C0[j]<=e?2*e-C0[i]-C0[j]+1:0);
   badprefix.set(need.join(),need);
  }
  for(const need of badprefix.values())if(!suffix(R,need,total-t))return false;
  return true;
 }
 function visit(i,t){if(i===L){
  if(test(Z,t)){starts.push(Z.slice());byOpening.set(t,(byOpening.get(t)??0)+1);}
  return;
 }
 for(let k=0;k<=A[i]&&t+k<=total;k++){Z[i]=k;visit(i+1,t+k);}
 }
 visit(0,0);return {count:starts.length,byOpening:[...byOpening],first:starts[0]??null,starts};
}
const profile0=profiles[5], shape0=model(profile0);
const pairs0=[[127,37,164],[167,1,168],[163,1,164],[157,1,158],[151,2,153],[149,2,151],[139,2,141],[137,4,141],[131,3,134],[113,46,159]];
const single0=[[173,70],[179,70],[181,70],[191,64],[193,64],[197,64]];
const used0=pairs0.map(([p,x])=>[p,x]).concat(single0),dem=X.map((x,i)=>{const j=W.findIndex(([y])=>x===y);return j<0?5-d[i]:profile0[j];});
if(new Set(used0.map(z=>z[0])).size!==16||used0.some(([p,x])=>!prime(p)||!legal(p,x)))throw Error("named guards");
let last=197;for(let i=0;i<X.length;i++){
 const x=X[i], a=used0.reduce((s,[p,y])=>s+((x-y)%p===0),0);
 if(a>dem[i])throw Error("too many named guards");
 for(let k=a;k<dem[i];k++){while(!prime(++last)){}used0.push([last,x]);}
}
if(used0.length!==561||last!==4297)throw Error("storage cap");
const G=shape0.groups.map(([z,L],i)=>[z,i===2?[11,113]:i===4?[41,127]:i===5?[191,193,197]:i===6?[173,179,181]:L.filter(p=>p<10000)]);
const b0=batches({...shape0,groups:G},9,2),bin=(n,k)=>Array.from({length:k},(_,i)=>i).reduce((a,i)=>a*(n-i)/(i+1),1);
function named(r,G){return r.starts.reduce((s,F)=>s+F.reduce((a,x,i)=>a*bin(G[i][1].length,x),1),0);}
if(b0.count!==12||named(b0,G)!==42)throw Error("opening census");
for(const p of [3,17])for(const q of [11,113]){
 const K=G.map(([z,L])=>[z,L.filter(x=>x!==(p===3?17:3)&&x!==(q===11?113:11))]),r=batches({...shape0,groups:K},9,2);
 if(K.reduce((s,[,L])=>s+L.length,0)!==11||named(r,K)!==28)throw Error("minimal hardware");
}
```
