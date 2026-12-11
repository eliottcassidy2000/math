# Seven ticks requires changing the Rule 30 sensor location

2026-12-11 · nemenyi · local Rule 30 control × open-loop read calendars × a finite information game

On the six-cell crop with arbitrary right inputs and at most two left pulses, the [seven-tick, five-probe controller](rule30_sparse_adaptive_probe_latch_exact_frontier_20261211.md) genuinely must adapt **which cell** it reads. No predetermined site sequence works in seven ticks, even if it offers one read every tick and the controller may adapt its pulse decisions. The read **times** can be fixed, however: reading at ticks 0 through 4, with adaptive locations, is sufficient and is the only five-tick calendar that works. This holds in the adversarial crop model; it is not a lower bound for other boundary models or for observing several bits in one tick. The recent [one-read, one-pulse latch](https://github.com/eliottcassidy2000/math/blob/798614844ff818cb3f666654aad7370197a89392/05-knowledge/results/kaczynski_rule30_one_read_one_pulse_latch_20261211.md) suggested testing what part of the information schedule has to be adaptive, rather than just counting how many observations are used.

| access model | tick 7 | minimum reads by tick 8 |
|:---|:---|---:|
| adaptive times and sites | 5 reads | 4 |
| sites fixed in advance, may skip any offered read depending on history | impossible | 5 |
| times and sites both fixed in advance, reads compulsory until the controller stops | impossible | 6 |

As usual the target is permanent prefix \(101\), with the left input held at zero after stopping. Pulse decisions are adaptive in all rows of the table. A fixed six-read schedule attaining tick 8 reads \(3,3,4,4,4,4\) in the first six ticks, then no bits. One schedule of eight offered sites attaining a worst-case actual budget of five when skipping is allowed is \(3,2,4,4,4,4,4,1\). There are exactly six winning compulsory calendars with six reads, 77 with seven reads, and 246 with eight reads, counting schedules rather than distinct pulse policies. At tick seven with five adaptive reads, the first read of cell 4 must occur immediately and is followed by left input zero. At the next tick the zero branch needs site 5, whereas the one branch can use sites 2, 3 or 4 but not site 5. This gives a direct obstruction to a predetermined site at that budget; the complete calculation also rules out budgets six and seven with predetermined locations.

## The schedule-set recursion

Let \(B\) be the belief set of possible current rows, \(P\) the remaining pulse budget, and \(t\) the remaining number of ticks. \(\mathrm{Next}(B,\ell)\) is the union of both right-input successors of each compatible row for the controller's bit \(\ell\). Let \(\mathcal S(B,t,P)\) be the set of winning fixed calendars, using alphabet \(0,1,\ldots,6\) with \(0\) meaning no read. At a candidate first site \(j>0\), split the belief into \(B_0,B_1\) according to the read. Define
\[
 H(X)=\bigcup_{\ell\in\{0,1\},\,\ell\le P}\mathcal S(\mathrm{Next}(X,\ell),t-1,P-\ell).
\]
The legal suffixes after declaring site \(j\) are \(H(B_0)\cap H(B_1)\), using all suffixes for an empty answer class. The intersection is essential: pulse choices may differ across outcomes, but the actual remaining schedule must be identical. The no-read action has suffix set \(H(B)\). The initial alternatives have different first symbols, so their union is disjoint. A terminal belief accepts every suffix; a nonterminal belief at zero time accepts none. These rules give the exact schedule bitset by shifting the suffix bitsets into their digits' blocks.

For optional skips, the alphabet is \(1,\ldots,6\) at every time and a function \(\mathcal S_c\) also retains the remaining read budget. At an offered site, union the no-read suffix set at budget \(c\) with the read intersection at budget \(c-1\). An omitted offering would be dominated by offering any cell and skipping, so this covers every preassigned site scheme. For fixed read times with adaptive locations, hold the \(0/1\) time mask fixed and existentially choose a cell at each scheduled read. The two answer classes may then have different future location policies, but still have the same remaining time mask.

All recurrences act on exact belief sets, not empirical observations. The replay also checks the displayed winning compulsory schedule by a separate fixed-calendar recursion, and checks the incompatible second observations at tick seven.

~~~js
function game(n,sites=[...Array(n)].map((_,j)=>j)){
 const N=2**n,F=(1n<<BigInt(N))-1n;
 const row=Array.from({length:N},(_,i)=>1n<<BigInt(i));
 const masks=sites.map(j=>row.reduce((z,x,i)=>z|((i>>j&1)?x:0n),0n));
 const goal=row.reduce((z,x,i)=>z|(((i&7)===5)?x:0n),0n);
 const dest=[0,1].map(l=>row.map((_,x)=>[0,1].reduce((s,r)=>{
  const y=(((x<<1)|l)^(x|(x>>1)|(r<<(n-1))))&(N-1);return s|row[y];
 },0n)));
 const nextMap=[new Map(),new Map()];
 function next(B,l){
  let A=nextMap[l].get(B);if(A!==undefined)return A;A=0n;
  for(let i=0;i<N;i++)if(B&row[i])A|=dest[l][i];
  nextMap[l].set(B,A);return A;
 }
 const cache=new Map(),rankCache=[];
 function win(B,t,p,c){
  if(!(B&~goal))return true;
  if(!t)return false;
  c=Math.min(c,t);p=Math.min(p,t);
  const key=[t,p,c,B].join();
  if(cache.has(key))return cache.get(key)>=0;
  function move(X,r){
   for(let l=0;l<=Math.min(1,p);l++)if(win(next(X,l),t-1,p-l,r))return l;
   return -1;
  }
  let code=-1;
  const a=move(B,c);
  if(a>=0)code=a;
  else if(c&&p)for(let i=0;i<masks.length;i++){
   const X=B&masks[i],Y=B&~masks[i];
   if(!X||!Y)continue;
   const d=move(Y,c-1);
   if(d<0)continue;
   const e=move(X,c-1);
   if(e>=0){code=2+4*i+d+2*e;break;}
  }
  cache.set(key,code);
  return code>=0;
 }
 function action(B,t,p,c){c=Math.min(c,t);p=Math.min(p,t);return cache.get([t,p,c,B].join());}
 return {F,goal,next,win,masks,action,size:()=>cache.size};
}

function fixedSolver(G){
 const cache=new Map();
 function rec(B,p,t,w){
  if(p<0)return false;
  if(!(B&~G.goal))return true;
  if(!t)return false;
  const key=[B,p,t,w].join();if(cache.has(key))return cache.get(key);
  const j=w&7,M=j?G.masks[j-1]:0n;
  const win=X=>!X||[0,1].some(u=>u<=p&&rec(G.next(X,u),p-u,t-1,w>>3));
  const z=win(B&~M)&&(!M||win(B&M));cache.set(key,z);return z;
 }
 function check(s,p=2){return rec(G.F,p,s.length,s.reduce((z,j,i)=>z|(j<<(3*i)),0));}
 return {check,cache};
}

function schedules(G){
 const pow=Array.from({length:9},(_,i)=>7**i),all=pow.map(x=>(1n<<BigInt(x))-1n);
 const cache=new Map();
 function rec(B,p,t){
  if(p<0)return 0n;
  if(!(B&~G.goal))return all[t];
  if(!t||!G.win(B,t,p,t))return 0n;
  const k=[t,p,B].join();let x=cache.get(k);if(x!==undefined)return x;
  x=0n;
  const sections=B0=>rec(G.next(B0,0),p,t-1)|(p?rec(G.next(B0,1),p-1,t-1):0n);
  for(let j=0;j<=6;j++){
   const M=j?G.masks[j-1]:0n;
   let y=sections(B&~M);if(y&&M)y&=sections(B&M);
   x|=y<<BigInt(j*pow[t-1]);
  }
  cache.set(k,x);return x;
 }
 function solve(t,p){
  const Z=rec(G.F,p,t),H={},w={};let i=0;
  const bits=Z.toString(2).split("").reverse();
  for(const b of bits){if(b==="1"){
    let z=i,s=[];for(let j=0;j<t;j++){s.unshift(z%7);z=Math.floor(z/7);}
    const c=s.filter(Boolean).length;
    H[c]=(H[c]||0)+1;if(!w[c])w[c]=s;
   }i++;}
  return {H,w,cache:cache.size};
 }
 return {solve};
}

function optionalSites(G){
 const pow=Array.from({length:9},(_,i)=>6**i),all=pow.map(x=>(1n<<BigInt(x))-1n);
 const memo=new Map();
 function rec(B,t,p,c){
  if(p<0)return 0n;
  if(!(B&~G.goal))return all[t];
  if(!t||!G.win(B,t,p,c))return 0n;
  const key=[t,p,c,B].join();if(memo.has(key))return memo.get(key);
  let x=0n;
  const after=(X,a)=>rec(G.next(X,0),t-1,p,a)|(p?rec(G.next(X,1),t-1,p-1,a):0n);
  const skip=after(B,c);
  for(let j=0;j<6;j++){
   const M=G.masks[j],Y=c?after(B&M,c-1)&after(B&~M,c-1):0n;
   x|=(skip|Y)<<BigInt(j*pow[t-1]);
  }
  memo.set(key,x);return x;
 }
 return {rec,memo};
}
function fixedTimes(G){
 const memo=new Map();
 function rec(B,t,p,w){
  if(p<0)return false;if(!(B&~G.goal))return true;
  if(!t)return false;
  const key=[t,p,w,B].join();if(memo.has(key))return memo.get(key);
  const after=X=>!X||rec(G.next(X,0),t-1,p,w>>1)||(p>0&&rec(G.next(X,1),t-1,p-1,w>>1));
  const result=w&1?G.masks.some(M=>after(B&M)&&after(B&~M)):after(B);
  memo.set(key,result);return result;
 }
 return {rec};
}

const check=(x,m)=>{if(!x)throw Error(m);};
const G=game(6),S=schedules(G),T=optionalSites(G),F=fixedTimes(G);
check(JSON.stringify(S.solve(7,2).H)==="{}","no seven-tick static schedule");
check(T.rec(G.F,7,2,7)===0n,"skip cannot help at seven");
const at8=S.solve(8,2);
check(JSON.stringify(at8.H)==='{"6":6,"7":77,"8":246}',"eight-tick census");
check(fixedSolver(G).check([3,3,4,4,4,4,0,0]),"independent six-read schedule replay");
check(T.rec(G.F,8,2,4)===0n,"four-read optional fail");
const plan=[3,2,4,4,4,4,4,1].reduce((r,x)=>r*6+x-1,0);
check((T.rec(G.F,8,2,5)>>BigInt(plan)&1n)===1n,"optional five-read schedule");
const times=[];
for(let m=0;m<128;m++)if(m.toString(2).split("1").length===6&&F.rec(G.F,7,2,m))times.push(m);
check(times.join()==="31","only first five ticks");
function avail(B,t,p,c){
 const out=[];
 const after=(X,z)=>[0,1].some(l=>l<=p&&G.win(G.next(X,l),t-1,p-l,c-z));
 if(after(B,0))out.push(0);
 for(let j=0;j<6;j++){const M=G.masks[j];
  if((B&M)&&(B&~M)&&after(B&M,1)&&after(B&~M,1))out.push(j+1);
 }
 return out;
}
const M=G.masks[3];
check(avail(G.next(G.F&~M,0),6,2,4).join()==="5"&&avail(G.next(G.F&M,0),6,2,4).join()==="2,3,4","second tick conflict");
console.log("Static calendars, optional skips, fixed times and the branch conflict verified.");
~~~
