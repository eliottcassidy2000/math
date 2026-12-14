'use strict';
// Node or any modern JavaScript runtime; all comparisons are exact.
const assert=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify({a,b}));};
const isPrime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>1;};
const primes=Array.from({length:215},(_,i)=>i).filter(isPrime);
const wheel=primes.filter(p=>p>=3&&p<=19), period=wheel.reduce((a,b)=>a*b,1);
const unit=new Uint8Array(period).fill(1);
for(const p of wheel)for(let i=0;i<period;i+=p)unit[i]=0;
let cut=-1,last=-1;
for(let i=0;i<period;i++)if(unit[i]){if(last>=0&&i-last>6){cut=i;break;}last=i;}
if(cut<0)throw Error('no wheel break');
const normalize=w=>{const a=w.map(x=>x-w[0]),b=w.map((_,i)=>w.at(-1)-w[w.length-1-i]);return a.join()<b.join()?a:b;};
function split(points,min,emit){
  let w=[];
  for(const x of points){if(w.length&&x-w.at(-1)>6){if(w.length>=min)emit(w);w=[];}w.push(x);}
  if(w.length>=min)emit(w);
}
function* wheelPoints(){for(let t=cut;t<cut+period;t++)if(unit[t%period])yield t;}
function cover(min){
  const todo=[], seen=new Set(),out=[];let max=0;
  split(wheelPoints(),min,w=>todo.push(w));
  while(todo.length){
    const w=normalize(todo.pop()),id=w.join();if(seen.has(id))continue;seen.add(id);
    max=Math.max(max,w.length);
    const p=primes.find(p=>p>19&&p<=w.length&&new Set(w.map(x=>x%p)).size===p);
    if(p===undefined){out.push(w);continue;}
    for(let r=0;r<p;r++)split(w.filter(x=>x%p!==r),min,x=>todo.push(x));
  }
  return {max,states:seen.size,out};
}
const R=cover(165),Q=cover(166);
assert([R.max,R.states,R.out.length,Q.states,Q.out.length],[214,47,16,23,0]);
assert([...new Set(R.out.map(w=>w.length))],[165]);
assert([...new Set(R.out.map(w=>2*w.at(-1)))],[1066]);
const union=[...new Set(R.out.flat())].sort((a,b)=>a-b);
const core=union.filter(x=>R.out.every(w=>w.includes(x)));
assert([union.length,core.length],[167,157]);
const left=[173,317],right=[8,38,92,107,210,303,420,492];
const saturated=primes.filter(p=>p>=3&&p<=union.length&&new Set(union.map(x=>x%p)).size===p);
assert(saturated,[47,61]);
function apex(w){
 const a=w.slice(1).map((x,i)=>x-w[i]-1);
 for(let n=a.length-1;n>0;n--)for(let i=0;i<n;i++)a[i]=Math.abs(a[i+1]-a[i]);
 return a[0];
}
const masks=R.out.map(w=>union.filter(x=>!w.includes(x)).join()).sort();
assert(masks,left.flatMap(a=>right.map(b=>[Math.min(a,b),Math.max(a,b)].join())).sort());
for(const a of left)for(const b of right){
 const w=union.filter(x=>x!==a&&x!==b);
 assert(apex(w),+(b===107));
 const taps=[0,4,32,36,128,132,160,164];
 assert(taps.reduce((s,i)=>s+w[i],0)%2,+(b===107));
}
// For actual starts no larger than the largest possible screen,
// only the components through the first breaking gap above 214 matter.
let w=[],small=[];
for(let n=3;;n+=2)if(isPrime(n)){
 if(w.length&&n-w.at(-1)>12){
   small.push([w[0],w.at(-1),w.length]);
   if(w.at(-1)>=214)break;
   w=[];
 }
 w.push(n);
}
assert(small,[[3,113,29],[127,293,32]]);
// Test the shared 157 sites only. Every full word must pass these screens.
// x is an actual prime at one end: + means x+2h, - means x-2h.
const lifted=primes.filter(p=>p>=3&&p<=89&&p!==47&&p!==61);
const rem=[47,61,97,101,103,107,109];
const mod=(x,p)=>(x%p+p)%p;
const limit=10n**33n;
function chart(sign){
 let M=1n,states=[0n];
 for(const p of lifted){
  const q=BigInt(p),bad=new Set(core.map(h=>mod(-sign*2*h,p)));
  const next=[];for(const a of states)for(let j=0n;j<q;j++){
   const n=a+M*j;if(!bad.has(Number(n%q)))next.push(n);
  }
  states=next;M*=q;
 }
 assert([M.toString(),states.length],['4145228792526255802345751238465',14400]);
 const bad=rem.map(p=>new Set(core.map(h=>mod(-sign*2*h,p))));
 const upper=limit+(sign<0?1066n:0n),surv=new Array(rem.length+1).fill(0);
 for(const a of states)for(let x=a;x<=upper;x+=M){
  if(x<=214n||x%2n===0n)continue;
  let j=0;surv[j]++;
  while(j<rem.length&&!bad[j].has(Number(x%BigInt(rem[j]))))surv[++j]++;
 }
 return surv;
}
assert(chart(1),[1736932,74029,9651,727,70,5,1,0]);
assert(chart(-1),[1736944,73869,9706,688,76,9,2,0]);
console.log('Verified: sharp admissible 165, 16 shapes, no actual start through 10^33.');
