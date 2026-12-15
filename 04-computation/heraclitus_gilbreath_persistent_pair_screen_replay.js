/* Centered Gilbreath screens: independent, shared-middle, persistent-pair, and exact depth-five comparison. */
undefined
function exactFive(lim=100000,D=48){
const sieve=new Uint8Array(lim);for(let p=2;p*p<lim;p++)if(!sieve[p])for(let j=p*p;j<lim;j+=p)sieve[j]=1;
const primes=[];for(let p=3;p<lim;p+=2)if(!sieve[p])primes.push(p);
const z=primes.slice(1).map((p,i)=>(p-primes[i])/2);
const gcd=(a,b)=>{b=Math.abs(b);while(b)[a,b]=[b,a%b];return a;};
function screen(i,t){
 let g=0,lo=z[i],hi=z[i],x=0;for(let j=0;j<=t;j++){const u=z[i+j];g=gcd(g,u-z[i]);lo=Math.min(lo,u);hi=Math.max(hi,u);if((j&t)===j)x^=u;}
 if(!g)return [0];
 const l=((x/(g&(-g)))|0)&1, out=[];for(let j=l*g;j<=hi-lo;j+=2*g)out.push(j);return out;
}
const states = z.slice(2).map((_,i)=>screen(i,2));
let B=states.map(row=>new Set(row)),P=states.slice(1).map((_,i)=>states[i].flatMap(x=>states[i+1].map(y=>[x,y])));
let exact5count=0, firstFailure=null;
const stat={removed:0,upper:0,lower:0,newBinary:0,first:null,firstUpper:null,firstBinary:null,by:{},actual:0,exact4:0};
let actual=z.slice();
for(let j=0;j<2;j++)actual=actual.slice(1).map((x,i)=>Math.abs(x-actual[i]));
for(let t=3;t<=D;t++){
 const S=z.slice(t).map((_,i)=>new Set(screen(i,t)));
 const bn=[],pn=[];const an=actual.slice(1).map((x,i)=>Math.abs(x-actual[i]));
 for(let i=0;i<S.length;i++){
  const s=S[i],b=new Set(),u=new Set();
  for(const x of B[i])for(const y of B[i+1]){const d=Math.abs(x-y);if(s.has(d))b.add(d);}
  for(const [x,y] of P[i]){const d=Math.abs(x-y);if(s.has(d))u.add(d);}
  if(!u.has(an[i])||[...u].some(v=>!b.has(v)))throw Error("containment");
  stat.actual++;
  if(t===5){
   const exact=new Set(), [a,b,c,d]=states.slice(i,i+4);
   const s3=[0,1,2].map(j=>new Set(screen(i+j,3))),s4=[0,1].map(j=>new Set(screen(i+j,4)));
   for(const x of a)for(const y of b)for(const z of c)for(const w of d){
    const v=[Math.abs(x-y),Math.abs(y-z),Math.abs(z-w)];
    if(v.some((h,j)=>!s3[j].has(h)))continue;
    const G=Math.abs(v[0]-v[1]),H=Math.abs(v[1]-v[2]);
    if(s4[0].has(G)&&s4[1].has(H)&&s.has(Math.abs(G-H)))exact.add(Math.abs(G-H));
   }
   if([...exact].some(v=>!u.has(v)))throw Error("depth 5 unsound");
   if(u.size>exact.size){exact5count++;firstFailure??={primes:primes.slice(i,i+7),base:states.slice(i,i+4),s3:s3.map(a=>[...a]),s4:s4.map(a=>[...a]),s5:[...s],relaxed:[...u],exact:[...exact],pairs:P[i]};}
  }
  if(t===4){
   const exact=new Set();const sl=new Set(screen(i,3)),sr=new Set(screen(i+1,3));
   for(const x of states[i])for(const y of states[i+1])for(const z of states[i+2]){
    const a=Math.abs(x-y),b=Math.abs(y-z),c=Math.abs(a-b);
    if(sl.has(a)&&sr.has(b)&&s.has(c))exact.add(c);
   }
   if(exact.size!==u.size||[...exact].some(v=>!u.has(v)))throw Error("exact");
   stat.exact4++;
  }
  if(u.size<b.size){
   const item={t,primes:primes.slice(i,i+t+2),base:states.slice(i,i+t-1),ind:[...b].sort((a,b)=>a-b),joint:[...u].sort((a,b)=>a-b),actual:an[i],parents:[...P[i]]};
   stat.first??=item;stat.removed++;stat.by[t]=(stat.by[t]??0)+1;
   const h=Math.max(...u),H=Math.max(...b);
   if(h<H){stat.upper++;stat.firstUpper??=item;}
   if(Math.min(...u)>Math.min(...b))stat.lower++;
   if(h<=1&&H>1){stat.newBinary++;stat.firstBinary??=item;}
  }
  bn.push(b);
  if(i>=P.length-1)continue;
  const right=new Map();for(const [y,z] of P[i+1]){if(!right.has(y))right.set(y,[]);right.get(y).push(z);}
  const uniq=new Map();
  for(const [x,y] of P[i]){const a=Math.abs(x-y);if(!s.has(a))continue;
   for(const z of right.get(y)??[]){const b=Math.abs(y-z);if(S[i+1].has(b))uniq.set(a+","+b,[a,b]);}}
  pn.push([...uniq.values()]);
 }
 B=bn;P=pn;actual=an;
}
return {exact5count,firstFailure};
}
const limit=+(process.argv[2]||100000), depth=+(process.argv[3]||48);
console.log(JSON.stringify({persistent:replay(limit,depth),exactFive:exactFive(limit,5)},null,2));
