// node replay.js [max exponent], default 18
const H=Math.log(2), N=2**(+process.argv[2]||18), marked=new Uint8Array(N+1);
function pow(a,k,p){let t=1;while(k){if(k%2)t=t*a%p;a=a*a%p;k=Math.floor(k/2)}return t}
const primes=[], rows=new Map();
for(let p=2;p<=N;p++) if(!marked[p]){
 if(p*p<=N) for(let j=p*p;j<=N;j+=p)marked[j]=1;
 if(p<5)continue;
 const a=p%3===2?0:pow(2,(p-1)/3,p)===1?2:-1;
 if(p<=1000){
  let roots=0, roots3=0, points=1;
  for(let x=0;x<p;x++){
   if(x*x*x%p===2)roots++;
   if((x*x*x+16)%p===0)roots3++;
   const y2=(x*x*x+4)%p;
   points+=1+(y2===0?0:pow(y2,(p-1)/2,p)===1?1:-1);
  }
  if(a!==roots-1||roots!==roots3)throw Error("torsion compare "+p);
  const key=p%3===1?String(a):"inert";
  if(p%12===1&&!rows.has(key))rows.set(key,{p,a,points});
 }
 if(a)primes.push({p,t:Math.log(p),b:a*Math.log(p)/Math.sqrt(p)});
}
const co=[1,-3,3,-1], events=[];
for(const {t,b} of primes) for(let j=0;j<4;j++) if(t+j*H<=Math.log(N))
 events.push([t+j*H,b*co[j]/H**3]);
events.sort((a,b)=>a[0]-b[0]);
const K=r=>r<=0||r>=3?0:r<=1?r:r<=2?3-2*r:r-3;
const mass=r=>r<=0?0:r<=1?r**3/3:r<=2?.5-(3-2*r)**3/6:r<=3?1+(r-3)**3/3:1;
const R=d=>{d=Math.abs(d);if(d>=3)return 0;let o=0;const bin=[1,6,15,20,15,6,1];for(let j=0;j<=6;j++)o-=((-1)**j)*bin[j]*Math.max(d+3-j,0)**3/6;return o};
let ep=0,u0=0,val=0,slope=0,E=0;
function advance(u){let d=u-u0, next=val+slope*d;E+=d*(val**2+val*next+next**2)/3;val=next;u0=u;}
for(let k=8;k<=Math.log2(N);k+=2){
 const U=k*H;
 while(ep<events.length&&events[ep][0]<=U){advance(events[ep][0]);slope+=events[ep++][1];}
 advance(U);
 let D=0;for(const {t,b} of primes){if(t>=U)break;D+=b*b*mass((U-t)/H)/H**3;}
 if(k===8){
  const P=primes.filter(({t})=>t<U);
  let sum=0;
  for(const {t,b} of P) for(const {t:v,b:w} of P){
   const z=U/H, a=t/H, c=v/H;
   if(a+3<=z&&c+3<=z){sum+=b*w*R(a-c)/H**3;continue;}
   const cut=[...new Set([0,z,...Array.from({length:4},(_,j)=>a+j),...Array.from({length:4},(_,j)=>c+j)].filter(x=>x>=0&&x<=z))].sort((x,y)=>x-y);
   for(let i=1;i<cut.length;i++){const x=cut[i-1],y=cut[i],f=K(x-a),g=K(x-c),F=K(y-a),G=K(y-c);sum+=b*w*(y-x)*(2*f*g+f*G+F*g+2*F*G)/(6*H**3)}
  }
  if(Math.abs(E-sum)>1e-7)throw Error("Gram vs independent sweep");
 }
 console.log({X:2**k,energy:E,diagonal:D,pairCorrection:E-D,residualFraction:E/D});
}
console.log([...rows]);
