# No universal quartic overlap period: a three-checkpoint obstruction on the full wheel

The [period-65 obstruction](https://github.com/eliottcassidy2000/math/blob/28abfdbc0829c973fa438590a6d219e139e13473/research/gilbreath-quartic-65-phase-overlap-first-layer-obstruction.md) leaves open whether a larger repeat period can make either two-checkpoint handoff guard universal. It cannot, even without restricting a change to one bit. At intercept **135**, the unrestricted full wheel already has an impossible segment. So neither arbitrary periodic schedules nor arbitrary aperiodic schedules can evade the wheel forever at that intercept. This is stronger than excluding projected modulus 65.

Use the same 81 legal maximal settings, wheel primes 3,5,7,11,13, and full period Q=15,015. At the three actual indices 12,503, 12,504, 12,505 the sets of safe palettes (those not stopped by the wheel) are exactly:

| j mod Q | f(j)+135 mod Q | safe palettes |
|---:|---:|---|
| 12,503 | 9,190 | precisely those requesting −24 |
| 12,504 | 1,263 | all 81 |
| 12,505 | 9,220 | precisely those not requesting −24 |

At the first phase, all eight core owners are stopped by old primes and −24 is the only new offset without a stop. At the last phase, the only core owner without an old-prime stop is 36, which is stopped by 13. To stop the whole palette one must remove that owner's duplication, and the only request there which itself stops is −24. All other requested offsets have a stop. In the middle phase no maximal palette stops; the replay below also checks entire state masks, not just counts.

**Previous/current guard.** An incoming change at the middle phase cannot remove −24 because both old and new settings must be safe at the previous phase. At the last phase a change cannot remove −24 either, because its outgoing palette is not safe at the current phase. With no change the last phase fails. This proof uses only which setting is safe, not the move distance.

**Current/next guard.** An incoming change at the middle phase is prohibited because its outgoing setting, still carrying −24, is not safe at the next phase. A change entering the last phase is likewise impossible. Equivalently, on the cyclic horizon the two conventions are exactly conjugate by delaying an entire schedule one phase: a current/next guarded switch at j becomes a previous/current guarded switch at j+1; the delayed setting is safe at a phase because it either stayed there previously or the undelayed switch certified outgoing safety. Advancing is the inverse.

Consequently there is **no universal overlap repeat length**, even allowing lengths larger than 15,015 or removing the one-bit move restriction. A three-checkpoint run starting at 12,503+Qk is impossible with either guard. Any same-model live run at this intercept has length at most Q+1, since every interval of Q+2 consecutive indices contains such a full triple. This is a wheel obstruction, not a bound for actual primes or for intercepts other than the verified one.

## Independent direct replay

```js
const Q=15015,b=135,P=[3,5,7,11,13],D=[0,2,6,8,30,32,36,38];
const N=[60,62,66,68,-30,-28,-24,-22];
const E=Array.from({length:256},(_,i)=>i).filter(e=>!(e&(e>>4)&15));
function safe(j,e){
 const h=((j*j%Q)**2+3*j+b)%Q;
 return !D.every((d,i)=>{
   if(e>>i&1)return P.some(p=>(h+d)%p===0)&&P.some(p=>(h+N[i])%p===0);
   return P.slice(0,4).some(p=>(h+d)%p===0);
 });
}
for(const e of E){
 if(safe(12503,e)!==Boolean(e&64)||!safe(12504,e)||safe(12505,e)===Boolean(e&64))
   throw Error("full-phase obstruction");
}
```

## Full intercept census for one-bit moves

Of the 15,015 full intercepts, exactly **14,879** admit a full-lap guarded closed walk; the other **136** admit no infinite guarded walk. For either two-checkpoint guard, **120** of the failures have a shortest dead segment of three checkpoints, and the remaining **16** need four. The certificate above is the first failing intercept. The 16 four-checkpoint failures use the physical move rule: at b=738, phases 10,530–10,533 have 27,81,81,27 safe palettes and require opposite choices in the same request coordinate at the endpoints. With the two-phase guard only one useful change in that coordinate is available; an actual left-to-right replacement requires two.

The exact finite walk test uses the 224 shifts that stop the original eight core offsets. For each intercept, the other phases allow every palette, so the transition can be evaluated only at the phases where some palette stops. A gap of at least ten between such phases includes eight unconstrained one-bit transitions, enough to connect any pair of states in the product of four three-vertex paths. Take one such gap out of the lap. A nonempty forward frontier on the rest of the lap is then sufficient to close via this gap, and an empty frontier is a genuine impossibility for every multi-lap or aperiodic schedule. The fallback in the replay checks an exact full period if there is no such gap; every reported failure is separately certified by a length-three or four dead segment. The current/next counts follow from the delay conjugacy and both shortest-witness lengths are checked separately.

```js
const certificate=()=>{
function build(){
 const W=15015, P=[3,5,7,11,13], D=[0,2,6,8,30,32,36,38], N=D.map((d,i)=>d+(i<4?60:-60));
 const E=Array.from({length:81},(_,t)=>{let e=0;for(let i=0;i<4;i++){let u=t%3;t=(t-u)/3;if(u)e|=1<<(i+4*(u-1));}return e});
 const rows=[];
 for(let s=0;s<W;s++){if(!D.every(d=>P.some(p=>(s+d)%p===0)))continue;
  let A=0,B=0;for(let i=0;i<8;i++){if(P.slice(0,4).some(p=>(s+D[i])%p===0))A|=1<<i;if(P.some(p=>(s+N[i])%p===0))B|=1<<i;}
  rows.push([s,E.map((e,i)=>(A&(255^e))===(255^e)&&(B&e)===e?i:-1).filter(i=>i>=0)]);
 }
 if(rows.length!==224)throw Error("row count");
 return {E,rows};
}
const data=build();
const result=(()=>{
const {rows,E}=data,W=15015,M=(1n<<81n)-1n;
const X=rows.map(r=>M^r[1].reduce((m,i)=>m|1n<<BigInt(i),0n));
const hot=Array.from({length:W},()=>[]);for(let j=0;j<W;j++){let v=((j*j%W)**2+3*j)%W;for(let z=0;z<rows.length;z++)hot[(rows[z][0]-v+W)%W].push(j*256+z);}
const move=E.map(e=>E.reduce((m,f,i)=>{let d=e^f;return !d||!(d&(d-1))?m|1n<<BigInt(i):m},0n));
const t=Array.from({length:11},(_,i)=>Array.from({length:256},(_,b)=>{let m=0n;for(let j=0;j<8&&i*8+j<81;j++)if(b>>j&1)m|=move[i*8+j];return m;}));
const spread=q=>{let m=0n;for(let i=0;q;i++,q>>=8n)m|=t[i][Number(q&255n)];return m;};

const pow2pop=new Uint8Array(256);for (let i=1;i<256;i++)pow2pop[i]=pow2pop[i>>1]+(i&1);
const pop=x=>{let n=0;while(x){n+=pow2pop[Number(x&255n)];x>>=8n;}return n;};
const make=(g,b)=>{const A=Array(g).fill(M);for(const x of hot[b])A[(x>>8)%g]&=X[x&255];return A;};
function run(A,L,offset){
 const n=A.length,next=offset===0,limits=Array(n).fill(0n);
 let min=82,i0=0;
 for(let i=0;i<n;i++){
   const vo=A[i];if(!vo)return [false,"empty",i];
   const p=pop(vo);if(p<min){min=p;i0=i;}
   limits[i]=vo&A[(i+(next?1:n-1))%n];
 }
 const adv=(u,i)=>(u&A[i])|(spread(u&limits[i])&limits[i]); 
 let u=A[i0]; const counts=[pop(u)];for(let j=1;j<=n;j++){u=adv(u,(i0+j)%n);if(!u)return [false,"dead",i0,j];}
 for(let starts=A[i0];starts;starts&=starts-1n){
  const s=starts&-starts;u=s;for(let j=1;j<=L&&u;j++)u=adv(u,(i0+j)%n);
  if(u&s)return [true];}
 return [false,"open",i0];
}
function compressed(g,b){
 const A=new Map();for(const x of hot[b]){const ph=(x>>8)%g;A.set(ph,(A.get(ph)??M)&X[x&255]);}
 const key=[...A.keys()].sort((a,b)=>a-b);
 if(!key.length)return [true,"constant"];
 if(key.some(k=>A.get(k)===0n))return [false,"empty",key.find(k=>A.get(k)===0n)];
 const len=key.length,diff=(a,b)=>(b-a+g)%g||g;
 const j=key.findIndex((_,i)=>diff(key[(i+len-1)%len],key[i])>=10);
 if(j<0)return run(make(g,b),g,1);
 let q=A.get(key[j]);let prev=key[j];
 const a=(q,C,G)=>(q&C)|(spread(q&G)&G);
 for(let k=1;k<len;k++){
   const ph=key[(j+k)%len],p=A.get(prev),c=A.get(ph),gap=diff(prev,ph);
   if(gap===1)q=a(q,c,p&c);else{
     q=a(q,M,p);
     if(gap>=10&&q)q=M;else for(let i=2;i<gap;i++)q=spread(q);
     q=a(q,c,c);
   }
   if(!q)return [false,"frontier",prev,ph];
   prev=ph;
 }
 return [true,"mixed-gap",j];
}
const B=[];
for(let b=0;b<W;b++)if(!compressed(W,b)[0])B.push(b);
const h=[{},{}];
for(const b of B){const A=make(W,b);
 for(const side of [0,1]){
  let hit=null;
  for(let len=2;len<=4&&!hit;len++)for(let j=0;j<W;j++){
   let q=A[j];
   for(let i=1;i<len&&q;i++){const p=(j+i)%W,G=A[p]&A[(p+(side===0?1:W-1))%W];q=(q&A[p])|(spread(q&G)&G);}
   if(!q){hit=len;break;}
  }
  h[side][hit??"long"]=(h[side][hit??"long"]??0)+1;
 }
}
if(B.length!==136||B[0]!==135||JSON.stringify(h)!=='[{"3":120,"4":16},{"3":120,"4":16}]')throw Error("full census");
console.log({passes:W-B.length,fails:B.length,h});})();return result;};certificate();
```
