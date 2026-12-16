# Seven robust prime collars: exact onset of the primorial law

The [robust 6/12 alias result](https://github.com/eliottcassidy2000/math/blob/a3dc3d6f93fdd79461b5adf8d510cc7ffa7c2c75/research/gilbreath-robust-composite-cover-primorial-laws-for-trace-aliases.md) proves eventual primorial laws from one exact capacity-saturating cover. The five 13-gap words and the two joined collars from the [sharp one-cover cutoff table](https://github.com/eliottcassidy2000/math/blob/28f6f16aef2b6b96728b68b835c09ede3f405086/research/gilbreath-six-twelve-sharp-composite-cover-cutoffs.md) need a higher first multiplicity. Here is the exact onset for each.

A fixed mark sets the start to 1 mod 6. Each even omitted site not already struck by the prime 3 must be covered by k distinct free primes p≥5, without any of them striking a protected endpoint. Let H be the number of holes, and S the sum over free primes of their maximal capacity minus one, truncated below at zero. Let p_j be the j-th prime, counting 2 and 3.

| Marked pattern | H | S | First k attaining the bound | First cutoff | Exact eventual minimum product |
|---|---:|---:|---:|---:|---|
| 1121221112111 | 21 | 19 | 4 | 331 | p_(21k−17)# |
| 1121222121112 | 25 | 26 | 4 | 383 | p_(25k−24)# |
| 1212212211122 | 27 | 27 | 3 | 263 | p_(27k−25)# |
| 1221112111221 | 23 | 23 | 4 | 353 | p_(23k−21)# |
| 2211122122121 | 27 | 28 | 3 | 257 | p_(27k−26)# |
| A then B, spacing 228 | 30 | 47 | 4 | 379 | p_(30k−45)# |
| B then A, spacing 192 | 30 | 44 | 4 | 397 | p_(30k−42)# |

At and above the onset, the greatest prime in the product is also the sharp least possible cutoff. Before the onset the table says that the capacity lower bound is not achieved by the cheapest prime bank; it is not a table of the actual earlier minima.

## Why the onset is a finite marked test

With m selected free primes there can be at most m+S strikes, so m≥kH−S and the product is at least the corresponding primorial. Every p above half the span can strike any one hole without striking another marked site: all offsets are even. To attain the displayed primorial every prime used must strike at full capacity, and the multiplicity at every hole must be exactly k. Therefore every multihole prime must be in the bank, and one can branch only on its maximum-capacity masks, rejecting a mask once it would overfill a hole.

After selecting those masks, distribute the capacity-one primes at most half the span by ordinary augmenting-path matching to the remaining hole slots (each hole has k minus its current coverage many slots). The larger primes are unrestricted and fill the other slots. Thus the replay's finite search proves failure of the primorial bank at the lower multiplicities as well as giving explicit CRT phases at onset. All its onset cutoffs exceed half the span. Appending the next H primes, one for each hole, proves the exact all-prime law for all larger k.

At spacing 228 the third layer already fails at hole 286: any full-capacity choices at 5,17,67,137 hit it. At spacing 192 there is a different obstruction. Primes 13,23,61 fill hole 250, fixing which maximum-capacity option 7 can take. Then 198 is full from 5,7,13 and 58 is full from 5,7,73. Every maximum-capacity choice at 79 hits one of those two full holes. Thus the closer pair not only pays the higher final bill; its three-layer capacity failure comes from an incompatible choice, not a single forced four-prime pile.

## Reproduce the cutoffs and witnesses

The returned phase arrays list struck offset residues, in increasing free-prime order. The actual start chooses their negatives. This only forces composites at the omitted positions, never primes at the endpoints.

```js

const W=["1121221112111","1121222121112","1212212211122","1221112111221","2211122122121","22111212","1212221","1222121"];
const P=[];for(let p=2;p<=180;p++)if(!P.some(q=>p%q===0))P.push(p);
const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c};
function data(w){
 let E=[0,4];for(let a of w)E.push(E.at(-1)+6*+a);let H=Array.from({length:E.at(-1)/2},(_,i)=>2*i+2).filter(x=>!E.includes(x)&&x%3!==2);
 if(H.length>30)throw Error(H.length);
 const G=p=>{let e=new Set(E.map(x=>x%p)),g=Array(p).fill(0);
 for(let i=0;i<H.length;i++)if(!e.has(H[i]%p))g[H[i]%p]|=1<<i;
 let A=[...new Set(g)];return A.filter((x,i)=>!A.some((y,j)=>i!==j&&(x&y)===x));};
 return {E,H,G,F:(1<<H.length)-1};
}

function join(w,z,d){let A=data(w),B=data(z);const E=[...A.E,...B.E.map(x=>x+d)],H=[...A.H,...B.H.map(x=>x+d)];if(H.length>30)throw Error(H.length);return {E,H,F:(1<<H.length)-1};}

function capacity(O){let P=[];for(let n=2;n<=3000;n++)if(P.every(p=>n%p))P.push(n);let cap=[];
  for(let p of P.filter(p=>p>=5&&p<=O.E.at(-1)/2)){let A=Array(p).fill(0),protect=new Set(O.E.map(x=>x%p));for(let i=0;i<O.H.length;i++)if(!protect.has(O.H[i]%p))A[O.H[i]%p]|=1<<i;let c=Math.max(...A.map(pc)),m=[...new Set(A.filter(x=>pc(x)===c))];cap.push({p,c,m});}
  const capF=cap.filter(x=>x.c>1),S=cap.reduce((s,a)=>s+Math.max(0,a.c-1),0),good=P.filter(p=>p>=5&&!cap.some(x=>x.p===p&&x.c===0));
  return {cap,capF,S,good};
}
function witness(O,k){
 const {S,good,cap,capF}=capacity(O),J=k*O.H.length-S;if(J<=0)return {ok:false};
 const Q=good.slice(0,J),last=Q.at(-1);
 if(capF.some(x=>x.p>last))return {ok:false,last,missing:true};
 const multi=capF.slice().sort((a,b)=>a.m.length-b.m.length||b.c-a.c),small=cap.filter(x=>x.c===1&&x.p<=last),D=O.E.at(-1)/2;
 const ht=new Uint8Array(O.H.length),ph=new Map();let nodes=0;
 const idx=m=>O.H.flatMap((h,i)=>m>>i&1?[i]:[]);
 const gp=multi.map(x=>x.m.map(m=>({m,id:idx(m)})));
 function tail(){
  let slot=[];for(let h=0;h<ht.length;h++)for(let c=ht[h];c<k;c++)slot.push(h);
  const owner=new Int32Array(slot.length).fill(-1);
  const A=small.map(x=>slot.flatMap((i,j)=>x.m.some(m=>m>>i&1)?[j]:[]));
  function match(i,seen){for(let j of A[i])if(!seen[j]){seen[j]=1;if(owner[j]===-1||match(owner[j],seen)){owner[j]=i;return true;}}return false;}
  for(let i=0;i<small.length;i++)if(!match(i,new Uint8Array(slot.length)))return null;
  let carry=Q.filter(p=>p>D),j=0,assign=new Map(ph);
  for(let i=0;i<slot.length;i++)if(owner[i]===-1)assign.set(carry[j++],O.H[slot[i]]);else assign.set(small[owner[i]].p,O.H[slot[i]]);
  if(j!==carry.length)throw Error("leftover");
  return Q.map(p=>assign.get(p)%p);
 }
 function walk(i){
   nodes++;if(i===multi.length)return tail();
   let x=multi[i];
   for(let h of gp[i].filter(x=>x.id.every(j=>ht[j]<k)).sort((a,b)=>a.id.reduce((s,i)=>s+ht[i],0)-b.id.reduce((s,i)=>s+ht[i],0))){
    for(let j of h.id)ht[j]++;
    ph.set(x.p,O.H[h.id[0]]);
    let a=walk(i+1);if(a)return a;
    for(let j of h.id)ht[j]--;
   }
   return null;
 }
 const a=walk(0);
 if(a){
  if(O.E.some(e=>Q.some((p,i)=>e%p===a[i])))throw Error("endpoint");
  if(O.H.some(e=>Q.filter((p,i)=>e%p===a[i]).length!==k))throw Error("hole");
 }
 return {ok:!!a,last,q:Q.length,nodes,a};
}

const cases=[...W.slice(0,5).map(w=>data(w)),join(W[6],W[7],228),join(W[7],W[6],192)];
const expect=[[21,19,4,331],[25,26,4,383],[27,27,3,263],
 [23,23,4,353],[27,28,3,257],[30,47,4,379],[30,44,4,397]];
for(let i=0;i<cases.length;i++){
 const d=cases[i],[h,s,t,p]=expect[i],a=capacity(d);
 if(d.H.length!==h||a.S!==s||a.cap.some(b=>b.c===0))throw Error(i);
 for(let k=1;k<t;k++)if(witness(d,k).ok)throw Error([i,k]);
 const z=witness(d,t);
 if(!z.ok||z.last!==p||p<=d.E.at(-1)/2)throw Error([i,z]);
 console.log(i,t,z.last,z.a);
}

```
