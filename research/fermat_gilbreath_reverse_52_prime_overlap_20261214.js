'use strict';
// Node 18+, no packages. Default sieve end 10^8; give 300000000 to verify the wider six-driver lift.
const max=Number(process.argv[2]||100000000);
const eq=(x,y)=>x.length===y.length&&x.every((a,i)=>a===y[i]);
const ck=(v,s)=>{if(!v)throw Error(s);};
function edge(row){const a=[];while(row.length){a.push(row[0]);row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));}return a;}
const desired=r=>Array.from({length:r},(_,i)=>i%2?2:5);
function inverse(w){
 let A=[[w.at(-1)]];
 for(let j=w.length-2;j>=0;j--){
  const B=new Map;
  for(const v of A){
   const x=[w[j]];
   function extend(i){
    if(i===v.length){if(j||x.every(h=>h>0))B.set(x.join(),x.slice());return;}
    const a=x.at(-1),b=v[i];
    for(const y of b?[a+b,a-b]:[a])if(y>=0){x.push(y);extend(i+1);x.pop();}
   }
   extend(0);
  }
  A=[...B.values()];
 }
 return A;
}
let overlaps=[];
function admiss(a){const S=[0];for(const v of a)S.push(S.at(-1)+2*v);return [3,5,7,11,13].every(p=>p>S.length||new Set(S.map(v=>v%p)).size<p);}
for(let r=3;r<=7;r++){
 const A=inverse(desired(r));
 for(let n=r;n<2*r;n++){
  const k=2*r-n, map=new Map(), rows=[];
  for(const y of A){const b=y.slice().reverse(),v=b.slice(0,k).join(),z=map.get(v)||[];z.push(b);map.set(v,z);}
  for(const a of A)for(const b of map.get(a.slice(-k).join())||[])rows.push(a.concat(b.slice(k)));
  ck(rows.every(a=>eq(edge(a).slice(0,r),desired(r))&&eq(edge(a.slice().reverse()).slice(0,r),desired(r))),'edge inversion');
  overlaps.push([r,n,rows.length,rows.filter(admiss).length]);
 }
}
// Trial division independently checks the prime witnesses and all odd integers in those short packets.
function prime(n){if(n===2)return true;if(n<2||n%2===0)return false;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;}
function packet(a,b){const P=[];for(let n=a;n<=b;n+=2)if(prime(n))P.push(n);ck(P[0]===a&&P.at(-1)===b,'prime endpoints');return P.slice(1).map((x,i)=>(x-P[i])/2);}
const exact=packet(7378219,7378307);
ck(eq(edge(exact),[5,2,5,2,2,0])&&eq(edge(exact.slice().reverse()),[5,2,5,2,2,0]),'four-reading tight witness');
ck(eq(edge(packet(34522459,34522603)),desired(6)),'left six-reading witness');
ck(eq(edge(packet(249319487,249319607).reverse()),desired(6)),'right six-reading witness');
const root=Math.floor(Math.sqrt(max)), small=new Uint8Array(root+1), primes=[];
for(let p=3;p<=root;p+=2)if(!small[p]){primes.push(p);for(let i=p*p;i<=root;i+=2*p)small[i]=1;}
const G=new Uint32Array(32),P=new Uint32Array(32),buf=new Uint32Array(8),stats={};
for(let r=3;r<=8;r++)stats[r]={left:0,right:0,firstLeft:null,firstRight:null,latestLeft:null,firstCommon:null,shortest:null};
let prev=0,slot=0,pi=1;
function good(r,left){for(let j=0;j<r;j++)buf[j]=G[(left?slot-r+j:slot-1-j)&31];for(let j=0;j<r;j++){if(buf[0]!==((j&1)?2:5))return false;for(let k=0;k<r-j-1;k++)buf[k]=Math.abs(buf[k+1]-buf[k]);}return true;}
for(let A=3;A<=max;A+=4000000){
 const B=Math.min(max,A+3999998), s=new Uint8Array(((B-A)>>1)+1);
 for(const p of primes){let x=Math.max(p*p,Math.ceil(A/p)*p);if(!(x&1))x+=p;for(;x<=B;x+=2*p)s[(x-A)>>1]=1;}
 for(let p=A;p<=B;p+=2)if(!s[(p-A)>>1]){
  const gap=prev?(p-prev)>>1:0;if(prev){G[slot&31]=gap;slot++;}prev=p;P[slot&31]=p;pi++;
  for(let r=3;r<=8&&r<=slot;r++){
   const z=stats[r],w={start:P[(slot-r)&31],end:p,piStart:pi-r,piEnd:pi};
   if(G[(slot-r)&31]===5&&good(r,true)){z.left++;z.firstLeft||=w;z.latestLeft=w;}
   if(gap===5&&good(r,false)){z.right++;z.firstRight||=w;if(z.latestLeft){const v={left:z.latestLeft,right:w,width:pi-z.latestLeft.piStart};z.firstCommon||=v;if(!z.shortest||z.shortest.width>v.width)z.shortest=v;}}
  }
 }
}
for(const z of Object.values(stats))delete z.latestLeft;
if(max===100000000){ck(pi===5761455,'pi(10^8)');ck(stats[4].shortest.width===6&&stats[5].shortest.width===65536&&stats[6].left===2&&stats[6].right===0,'100M checks');}
console.log(JSON.stringify({max,pi,overlaps,stats},null,2));