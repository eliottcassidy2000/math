# Exact compatibility and feedback timing in the minimum cap-30 pools

**Finite exact, in the physical seam model.** There are 3,326 known minimum 20-depth pools for one lie plus one flagged erasure. Of those, exactly **2,418** (22 of 42 tap-mask multiplicity profiles) support the following specific optimal architecture: 11 fixed independent successful taps, one optional basis replacement on the early-erasure branch, then an adaptive finish in four successful taps. The other 908 pools fail that architecture; this does not exclude a more general 16-query decoder there.

A separate negative result **does cover all strategies with only final successful-read feedback**: an optimal 16-read mixed-fault decoder in a minimum pool cannot postpone reading-dependent choice of depth until after 14 successful taps, even if all earlier choices can react arbitrarily to erasure flags.

The [distance-four pool census](https://github.com/eliottcassidy2000/math/blob/2ced043012009fbb20fbffd9d4913b997e8b2c02/research/gilbreath-cap30-seam-distance-four-sharp-twenty-taps.md) fixes the 12 required depths and reduces the remaining eight positions to a capacity-constrained multicover. The [first compatible pool](https://github.com/eliottcassidy2000/math/blob/2b6c521ebf22d99677410682628c17ff8447ebdc/research/littlewood-gilbreath-cap30-mixed-fault-sharp-twenty-depth-pool.md) established simultaneous attainability of the two optima. Here equal masks may exchange physical depth labels, so compatibility is constant on each multiplicity profile, but distinct equal-mask depths remain distinct available queries.

## Basis-first test

For each 11-subset, use the chosen independent readings as coordinates. Subtract the provisional vector from all candidates and from their expected replies. The state is the zero correction with one lie available, and eleven unit corrections with no lie left. It is the same state on every observed basis transcript. A tree node retains two sets, clean and spent. At depth l successful reads remaining, its no-further-erasure binary weight is (l+1)·|clean|+|spent|. Initially it is 16, so every ordinary split of a feasible four-successful-read suffix must divide that weight exactly in half. The erasure child simply deletes the chosen tap while keeping l unchanged and forbidding another erasure. This gives an exhaustive tree test, including each replacement basis. A positive answer is a real strategy using no repeated physical depth. The same recursion rejects a basis only after testing all corresponding trees.

## Why final-only feedback fails

Consider a putative protocol that reaches 14 successful bits before making a bit-dependent choice of depth, with at most one further successful bit. In the absence of flags its first 14 depths are fixed. Rank below 11 is already impossible: a no-lie transcript leaves at least two pristine candidates, and one additional binary reply cannot distinguish them with the lie still available.

At rank 11 use the **three-bit syndrome** of the 14-prefix. By the [original Hamming syndrome construction](https://zoo.cs.yale.edu/classes/cs323/doc/Hamming.pdf), the 14 possible single flips have syndromes given by the individual check columns. The zero syndrome must contain none of these columns (the clean frame already occupies both possible final replies). Each nonzero syndrome can contain at most two columns. Therefore all seven nonzero syndromes must be paired, exactly twice each. For each paired syndrome the lie has already been spent. The last read must separate the pair of resulting messages. If one flag is still available, there must be **two distinct** unused separators for each pair, since the first can be erased.

The finite check over all 42 profiles finds just ten profiles with any final-only 14-prefix even after the erasure has already been spent; they account for 431 physical pools. It finds 24 prefixes up to the displayed physical representatives. In those profiles the same 24 prefixes also have two separators per pair. But in each profile all such prefixes share at least **12 mandatory physical depths**. Choose any of those depths. The adversary erases it when it is read along the nominal path. No allowed 14-success prefix on that branch can use the erased depth, whereas every good prefix in the very same pool contains it. This is impossible no matter how the protocol replans its other taps on seeing the flag. The obstruction concerns the timing of content feedback, not only fixed-versus-adaptive read counts.

Compare the [old temporal Pascal-twist decoder](https://github.com/eliottcassidy2000/math/blob/23be2e19bade5399a0aaef37378010524bacd598/research/gilbreath_exact_temporal_pascal_twist_decoder_20261214.md), where inversion and fault correction have different costs, and the [different 16-depth one-lie timing test](https://github.com/eliottcassidy2000/math/blob/559292886f577166491e272a29987494e2be869e/research/gilbreath-cap30-perfect-feedback-on-the-original-sixteen-depth-bank.md). The new obstruction is an intersection of all feasible prefixes, not a shortage of individual separators. Neither model is a prime-gap argument.

## Replay

Ten positive profile cases are seeded with their successful basis for speed; the replay verifies rather than trusts them, and exhausts all 167,960 eleven-subsets of a profile if no proposed basis succeeds. The final-only test exhausts all 14-subsets. Profile indices are internal zero-based enumeration indices.

```js
const W=[..."12122122111225515212521112212152521511211122121151525111212221211515252555515252555515255551555515555152525555155255515555155555"].map(Number),J=[12,19,31,51,68,77,79,86,103,105,113];
function taps(m){
 let r=W.slice();for(let i=0;i<11;i++)if(m>>i&1){let j=J[i];[r[j],r[j+1]]=[r[j+1],r[j]];}
 let a=4,A=[];for(let t=0;t<=129;t++){
  A.push(a);a=Math.abs(a-6*r[0]);
  r=r.map((x,i)=>Math.abs(x-r[(i+1)%128]));
 }return A;
}
const T=Array.from({length:2048},(_,i)=>taps(i));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const masks=T[0].map((v,t)=>J.reduce((m,_,i)=>m|(+(T[1<<i][t]!==v)<<i),0));
for(let t=0;t<130;t++)if(new Set(T.map(x=>x[t])).size>2||
 T.some((x,i)=>+(x[t]!==T[0][t])!==(pc(i&masks[t])&1)))throw Error("nonlinear");
if(masks[128]||masks[129])throw Error("late mark");
const hit=(m,x)=>pc(m&x)%2;
const D=Array.from({length:2047},(_,i)=>masks.flatMap((m,t)=>hit(m,i+1)?[t]:[]));
const dist=(b)=>Math.min(...D.map(s=>b.filter(t=>s.includes(t)).length));

const P=[...new Set(D.filter(x=>x.length===4).flat())].sort((a,b)=>a-b);
if(P.join()!=="78,94,104,106,108,110,114,118,120,122,124,126")throw Error("forced");
const free=masks.filter((m,t)=>m&&!P.includes(t)), M=[...new Set(free)];
const B=M.map(m=>free.filter(q=>q===m).length);
let R=[];
for(let x=1;x<2048;x++){
 const d=4-P.filter(t=>hit(masks[t],x)).length;
 if(d>0)R.push([d,M.reduce((s,m,i)=>s|(hit(m,x)<<i),0)]);
}
R=R.filter(([d,s],i)=>!R.some(([e,t],j)=>i!==j&&e>=d&&(t&s)===t&&(e>d||s!==t||j<i)));
if(M.length!==19||R.length!==81)throw Error("reduction");
const choose=(n,k)=>k===0?1:choose(n-1,k-1)*n/k;

const profiles=[];
let z=new Uint8Array(B.length);
function go(i,left){
 if(i===B.length){
  if(left||!R.every(([d,s])=>{let n=0;for(let b=s;b;b&=b-1)n+=z[31-Math.clz32(b&-b)];return n>=d;}))return;
  const bank=P.slice();let mult=1;
  for(let j=0;j<B.length;j++){
   const ids=masks.flatMap((m,t)=>m===M[j]&&!P.includes(t)?[t]:[]);
   bank.push(...ids.slice(0,z[j]));mult*=choose(ids.length,z[j]);
  }
  profiles.push({bank,mult,profile:Array.from(z)});return;
 }
 for(let t=0;t<=Math.min(B[i],left);t++){z[i]=t;go(i+1,left-t);}
}
go(0,8);
if(profiles.length!==42||profiles.reduce((s,x)=>s+x.mult,0)!==3326)throw Error("pool census");

function solver(pool,masks){
 const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
 const pop=Uint8Array.from({length:4096},(_,i)=>pc(i));
 const label=pool.map(t=>masks[t]), L=label.length;
 const cache=new Map();
 function suffix(B,omit,e){
  const mask=B.reduce((s,i)=>s|(1<<i),0);
  const key=mask|((omit+1)<<20)|(e<<25);
  if(cache.has(key))return cache.get(key);
  const piv=new Int16Array(11), mix=new Int16Array(11);
  for(let j=0;j<11;j++){
   let x=label[B[j]], y=1<<j;
   while(x){const k=31-Math.clz32(x);
    if(piv[k]){x^=piv[k];y^=mix[k];}
    else {piv[k]=x;mix[k]=y;break;}
   }
   if(!x){cache.set(key,false);return false;}
  }
  const C=[];let balanced=false;
  for(let i=0;i<L;i++)if(i!==omit&&!(mask>>i&1)){
   let x=label[i],y=0;while(x){const k=31-Math.clz32(x);x^=piv[k];y^=mix[k];}
   C.push(y<<1);if(pop[y]===7)balanced=true;
  }
  if(!balanced){cache.set(key,false);return false;}
  const memo=new Map();
  function seek(cl,sp,l,e,used){
   const S=cl|sp;
   if((S&(S-1))===0)return true;
   if(!l)return false;
   const key=(cl|(sp<<12))+16777216*(used+1024*(l+8*e));
   if(memo.has(key))return memo.get(key);
   for(let i=0;i<C.length;i++)if(!(used>>i&1)){
    const h=C[i], u=used|1<<i, A=cl&~h,B=cl&h,X=(sp&~h)|B,Y=(sp&h)|A;
    if(pop[X]+l*pop[A]!==1<<(l-1)||pop[Y]+l*pop[B]!==1<<(l-1))continue;
    if(seek(A,X,l-1,e,u)&&seek(B,Y,l-1,e,u)&&(!e||seek(cl,sp,l,0,u))){memo.set(key,true);return true;}
   }
   memo.set(key,false);return false;
  }
  const ok=seek(1,4094,4,e,0);
  cache.set(key,ok);return ok;
 }
 function test(S){
  if(!suffix(S,-1,1))return null;
  const comp=Array.from({length:L},(_,i)=>i).filter(x=>!S.includes(x));
  let alts=[];
  for(let j=0;j<S.length;j++){
   const v=comp.find(t=>suffix(S.map((s,i)=>i===j?t:s),S[j],0));
   if(v===undefined)return null;
   alts.push(pool[v]);
  }
  return {basis:S.map(i=>pool[i]),alts};
 }
 return {test,cache};
}

function delayed(pool,masks){
 const N=pool.length,label=pool.map(t=>masks[t]),PC=Uint8Array.from({length:2048},(_,i)=>{let u=0;while(i){i&=i-1;u++;}return u;});
 const cache=new Map(), choices=[];let reserve=0, clean=0, worstEarly=0,core=(1<<N)-1;
 function check(Q,omit,need){
  const key=Q+((omit+1)<<20)+(need<<25);if(cache.has(key))return cache.get(key);
  let p=new Int16Array(11),c=new Int16Array(11),base=[],tail=[];
  for(let i=0;i<N;i++)if(Q>>i&1){let x=label[i],y=1<<base.length;
   while(x){let j=31-Math.clz32(x);if(!p[j])break;y^=c[j];x^=p[j];}
   if(x){let j=31-Math.clz32(x);p[j]=x;c[j]=y;base.push(i);}else tail.push(i);
  }
  if(base.length!==11){cache.set(key,false);return false;}
  function coeff(x){let y=0;while(x){let j=31-Math.clz32(x);x^=p[j];y^=c[j];}return y;}
  const seen=new Int16Array(8).fill(-1);seen[0]=0;let deltas=[];
  function add(s,b){if(s===0||seen[s]===-2)return false;if(seen[s]===-1)seen[s]=b;else {deltas.push(seen[s]^b);seen[s]=-2;}return true;}
  let C=tail.map(i=>coeff(label[i]));
  for(let j=0;j<11;j++)if(!add((C[0]>>j&1)|((C[1]>>j&1)<<1)|((C[2]>>j&1)<<2),1<<j)){
   cache.set(key,false);return false;
  }
  for(let j=0;j<3;j++)if(!add(1<<j,0)){cache.set(key,false);return false;}
  C=[];for(let j=0;j<N;j++)if(j!==omit&&!(Q>>j&1))C.push(coeff(label[j]));
  const value=deltas.every(d=>{let n=0;for(let c of C)if(PC[c&d]&1&&++n>=need)return true;return false;});
  cache.set(key,value);return value;
 }
 for(let Q=(1<<14)-1;Q<1<<N;){
  if(check(Q,-1,1)){clean++;core&=Q;}
  if(check(Q,-1,2)){reserve++;
   let alts=[];
   for(let i=0;i<N;i++)if(Q>>i&1){
    let T=Q^(1<<i), q=-1;
    for(let z=0;z<N;z++)if(!(Q>>z&1)&&check(T|(1<<z),i,1)){q=z;break;}
    if(q<0)break;alts.push(pool[q]);
   }
   worstEarly=Math.max(worstEarly,alts.length);
   if(alts.length===14)choices.push([Array.from({length:N},(_,i)=>i).filter(i=>Q>>i&1).map(i=>pool[i]),alts]);
  }
  const u=Q&-Q,x=Q+u;Q=x|(((x^Q)>>>2)/u|0);
 }
 return [clean,reserve,worstEarly,choices,pool.filter((_,i)=>(core>>i)&1)];
}

const quick=[null,null,null,null,null,null,null,[104,106,118,122,124,126,30,52,80,86,93],null,[94,110,118,124,126,32,62,80,84,86,93],null,null,null,null,null,null,[78,94,106,118,122,124,20,46,77,86,116],null,null,null,null,null,[108,110,114,122,124,126,20,30,52,84,93],null,null,[94,106,114,124,20,30,32,62,69,84,93],[108,118,122,124,126,30,62,80,84,86,102],[94,106,108,110,120,122,30,62,86,102,116],[94,104,106,110,118,120,126,30,62,86,112],null,null,null,[94,108,110,118,120,122,126,13,84,93,112],null,[94,104,114,118,120,126,13,30,32,84,116],null,null,null,null,null,null,null];
const expected=[2,5,7,9,12,16,18,20,22,23,25,26,27,28,31,32,33,34,35,36,38,39];
const good=[],timing=[];
for(let j=0;j<profiles.length;j++){
 const {bank,mult}=profiles[j],S=solver(bank,masks);
 let found=quick[j]?S.test(quick[j].map(t=>bank.indexOf(t))):null;
 for(let b=(1<<11)-1;!found&&b<1<<20;){
  const B=Array.from({length:20},(_,i)=>i).filter(i=>b>>i&1);
  found=S.test(B);
  const u=b&-b,x=b+u;b=x|(((x^b)>>>2)/u|0);
 }
 if(found)good.push(j);
 const [clean,reserve,_,choices,core]=delayed(bank,masks);
 if(clean)timing.push([j,clean,reserve,core.length]);
 if(choices.length||clean&&!core.length)throw Error("delayed decoder obstruction");
}
if(good.join()!==expected.join()||good.reduce((n,j)=>n+profiles[j].mult,0)!==2418)throw Error("basis census");
if(JSON.stringify(timing)!=="[[7,2,2,13],[9,2,2,13],[12,2,2,13],[16,2,2,13],[21,4,4,12],[24,4,4,12],[28,2,2,13],[30,2,2,13],[33,2,2,13],[39,2,2,13]]")throw Error("timing census");
```


## Follow-up: two final successful reads are exactly enough in 928 pools

If the protocol can redo the *plan* after the flagged erasure, but cannot use binary content to choose depths before 13 successful taps, exactly **23 profiles (928 physical pools)** work. Thus “wait until the final two successful replies” is sharp in those pools. This regime is genuinely distinct from the 11-basis plus one replacement architecture: the overlap is 13 profiles (742 physical pools). In particular 186 pools outside the earlier basis count nonetheless support a 16-read decoder. The two positive classifications together cover 2,604 minimum pools; these results do not classify arbitrary strategies on the remaining 722.

At a rank-eleven 13-prefix the checks have two-bit syndrome. The no-error syndrome contains one pristine candidate, of weight three when two successful replies remain, so exactly one flip must have syndrome zero. The remaining twelve flips split as four per nonzero syndrome. Rank deficiency cannot work: two pristine candidates already weigh six. Translate by the provisional frame, then test each of the four local candidate sets with the exact two-success recursion. The no-flag case must retain a fallback on either final query; after an early flag disappears the two-success problem has no erasure left.

For the flag-dependent prefix order there is a greedy *backward* certificate. Start with any robust 13-set Q (able to finish even with an erasure still available). A prospective last tap e is feasible exactly when some clean 13-set, one which can finish if the erasure has been spent, contains Q minus e and omits e. An erased e can then trigger the rest of that alternative set. Remove any feasible e and repeat. This is exact: moving such an e to the end of any feasible ordering only removes e from the prefix constraints of other taps, never adding a constraint. If no last tap is feasible, no order works. Unlike replacing just one fixed depth, this allows all later pre-feedback queries to change after the flag.

One witness pool is 78, 94, 104, 106, 108, 110, 114, 118, 120, 122, 124, 126, 30, 77, 109, 84, 86, 93, 102, 116. Its nominal 13-tap order is 93, 86, 77, 30, 126, 124, 122, 114, 94, 118, 106, 78, 104. The replay returns the alternative 13-sets and checks every profile. Append this to the previous replay (it uses the same profile generator).

```js
function delayedTwo(pool,masks){
 const N=pool.length,label=pool.map(t=>masks[t]),PC=Uint8Array.from({length:2048},(_,i)=>{let u=0;while(i){i&=i-1;u++;}return u;});
 const cache=new Map(), choices=[];let reserve=0, clean=0, worstEarly=0;
 function check(Q,omit,need){
  const key=Q+((omit+1)<<20)+(need<<25);if(cache.has(key))return cache.get(key);
  let p=new Int16Array(11),c=new Int16Array(11),base=[],tail=[];
  for(let i=0;i<N;i++)if(Q>>i&1){let x=label[i],y=1<<base.length;
   while(x){let j=31-Math.clz32(x);if(!p[j])break;y^=c[j];x^=p[j];}
   if(x){let j=31-Math.clz32(x);p[j]=x;c[j]=y;base.push(i);}else tail.push(i);
  }
  if(base.length!==11){cache.set(key,false);return false;}
  function coeff(x){let y=0;while(x){let j=31-Math.clz32(x);x^=p[j];y^=c[j];}return y;}
  let groups=[[0],[],[],[]], C=tail.map(i=>coeff(label[i]));
  for(let j=0;j<11;j++)groups[(C[0]>>j&1)|((C[1]>>j&1)<<1)].push(1<<j);
  groups[1].push(0);groups[2].push(0);
  if(groups[0].length!==2||groups.slice(1).some(x=>x.length!==4)){cache.set(key,false);return false;}
  let taps=[];for(let j=0;j<N;j++)if(j!==omit&&!(Q>>j&1))taps.push(coeff(label[j]));
  function enough(cl,sp,L,e,reads,used){
    const total=cl|sp;if((total&(total-1))===0)return true;if(!L)return false;
    for(let i=0;i<reads.length;i++)if(!(used>>i&1)){
     const h=reads[i],A=cl&~h,B=cl&h,X=(sp&~h)|B,Y=(sp&h)|A,U=used|1<<i;
     if(PC[X]+L*PC[A]!==1<<(L-1)||PC[Y]+L*PC[B]!==1<<(L-1))continue;
     if(enough(A,X,L-1,e,reads,U)&&enough(B,Y,L-1,e,reads,U)&&(!e||enough(cl,sp,L,0,reads,U)))return true;
    }
    return false;
  }
  const value=groups.every((g,s)=>{
   const reads=taps.map(x=>g.reduce((h,c,i)=>h|((PC[x&c]&1)<<i),0));
   return enough(s?0:1,s?15:2,2,need-1,reads,0);
  });
  cache.set(key,value);return value;

 }

const good=[], robust=[];
for(let Q=(1<<13)-1;Q<1<<20;){
 if(check(Q,-1,1))good.push(Q);
 if(check(Q,-1,2))robust.push(Q);
 const u=Q&-Q,x=Q+u;Q=x|(((x^Q)>>>2)/u|0);
}
let stuck=0;
for(const Q of robust){
 let T=Q, order=[], replacements=[];
 while(T){
  let next=0,witness=0;
  for(let b=T;b;b&=b-1){
   const e=b&-b, forward=T^e;
   const W=good.find(x=>!(x&e)&&(x&forward)===forward);
   if(W!==undefined){next=e;witness=W;break;}
  }
  if(!next)break;
  order.unshift(pool[31-Math.clz32(next)]);
  replacements.unshift(pool.filter((_,i)=>witness>>i&1));
  T^=next;
 }
 if(!T)return {good:good.length, robust:robust.length, order,replacements};
 stuck=Math.max(stuck,order.length);
}
return {good:good.length,robust:robust.length,stuck};
}
const two = [];
for(let j=0;j<profiles.length;j++){
 const {bank,mult}=profiles[j],w=delayedTwo(bank,masks);
 if(w.order)two.push(j);
}
if(two.join()!=="0,1,2,3,4,5,7,9,11,12,13,16,17,21,24,26,27,28,30,32,33,34,39"||
 two.reduce((n,j)=>n+profiles[j].mult,0)!==928||
 two.filter(j=>good.includes(j)).reduce((n,j)=>n+profiles[j].mult,0)!==742)
 throw Error("two-success census");
```
