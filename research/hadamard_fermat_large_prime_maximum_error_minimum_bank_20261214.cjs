const p=274177,o=128,L=64;
const keep=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026];
function pow(a,n,m){let z=1%m;for(;n;n=Math.floor(n/2),a=a*a%m)if(n%2)z=z*a%m;return z;}
const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;

const rows=[];for(let j=0;j<64;j++){const n=j+8,a=pow(2,pow(2,n-1,o),p),c=pow(2,2*n+3,p),F=(a*a+1)%p,R=new Uint32Array(Math.ceil(p/32));for(let i=0,x=a+1;i<p;i++,x+=c){if(x>=p)x-=p;if(sq[(x*x%p-F+p)%p])R[i>>5]|=1<<(i&31);}rows.push(R);}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}

const hist=new Uint32Array(65), low=[], all=[];
for(let z=0;z<p;z++){
 let u=0,v=0;
 for(let i=0;i<64;i++)if((rows[i][z>>5]^rows[(i+14)%64][z>>5])>>(z&31)&1){if(i<32)u|=1<<i;else v|=1<<(i-32);}
 const w=pop(u)+pop(v);hist[w]++;if(w<=28)low.push([z,u,v,w]);all.push(w);
}
console.log({h:Array.from(hist).map((n,i)=>[i,n]).filter(x=>x[1]).slice(0,12),low:low.length,ex:low.slice(0,3)});
if(hist[0]!==1||all[0]!==0||hist.slice(1,18).some(x=>x)||hist[18]!==128)throw Error('cycle cut histogram');

const cand=low.filter(x=>x[3]>0).sort((a,b)=>a[3]-b[3]||a[0]-b[0]);
let compatibility=0, bestPair=null, triple=null;
outer:for(let i=0;i<cand.length;i++){
 if(3*cand[i][3]>64)break;
 for(let j=i+1;j<cand.length&&cand[i][3]+2*cand[j][3]<=64;j++){
   const x=cand[i],y=cand[j];
   if((x[1]&y[1])||(x[2]&y[2]))continue;
   compatibility++;bestPair=[x[0],y[0]];
   const u=x[1]|y[1],v=x[2]|y[2],lim=64-x[3]-y[3];
   for(let k=j+1;k<cand.length && cand[k][3]<=lim;k++){const z=cand[k];if(!(z[1]&u)&&!(z[2]&v)){triple=[x[0],y[0],z[0]];break outer;}}
 }
}
if(triple||compatibility!==320||bestPair.join()!=='241015,243830')throw Error('packing audit');
const D=new Map();for(let i=0;i<64;i++)for(let j=i+1;j<64;j++){let d=0;for(let k=0;k<rows[i].length;k++)d+=pop(rows[i][k]^rows[j][k]);D.set(d,(D.get(d)||0)+1);}
if(Math.min(...D.keys())!==136722||D.get(136722)!==64)throw Error('full distance');
const omit=[0,...(triple??bestPair??[])];let q=1e9;
for(let i=0;i<64;i++)for(let j=i+1;j<64;j++){let d=0;for(let k=0;k<rows[i].length;k++)d+=pop(rows[i][k]^rows[j][k]);for(const z of omit)d-=((rows[i][z>>5]^rows[j][z>>5])>>(z&31))&1;q=Math.min(q,d);}
if(q!==136721)throw Error('punctured distance');console.log({omit,q,totalSlots:p-omit.length,maxErrors:Math.floor((q-1)/2)});
