const p=2521,N=1260,G=105;
function pow(a,n,m){let r=1%m;for(;n;n=Math.floor(n/2),a=a*a%m)if(n&1)r=r*a%m;return r;}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
const col=Array.from({length:p},()=>new Uint32Array(40));
for(let i=0;i<N;i++){
 const n=i+8,a=pow(2,pow(2,n-1,1260),p),c=pow(2,2*n+3,p),F=(a*a+1)%p,j=i>>2,r=i%4;
 for(let z=0,x=a+1;z<p;z++,x+=c){if(x>=p)x-=p;if(sq[(x*x%p-F+p)%p])col[z][10*r+(j>>5)]|=1<<(j&31);}
}
const g=pow(4,12,p),O=[],seen=new Uint8Array(p);
for(let j=1;j<p;j++)if(!seen[j]){const L=[];let k=j;do{L.push(k);seen[k]=1;k=k*g%p;}while(k!==j);if(L.length!==G)throw Error('orbit');O.push(L);}
function gram(i,j){const t=[];for(let r=0;r<4;r++){let d=0;for(let k=0;k<10;k++)d+=pop(col[i][10*r+k]^col[j][10*r+k]);t[r]=315-2*d;}return t[0]*t[2]+t[1]*t[3];}
const F=O.map(a=>O.map(b=>b.map(k=>gram(a[0],k))));

const Q=1n<<90n,abs=x=>x<0n?-x:x;
function atan(q){
 let r=0n;for(let i=0n;i<40n;i++)r+=(-1n)**i*(Q/((2n*i+1n)*q**(2n*i+1n)));return r;
}
const pi=16n*atan(5n)-4n*atan(239n),fac=[1n];for(let i=1n;i<=80n;i++)fac.push(fac.at(-1)*i);
const roots=Array.from({length:G},(_,k)=>{
 const a=2n*pi*BigInt(k<=52?k:k-G)/105n;
 let c=0n,s=0n;
 for(let i=0;i<=80;i++){
   const term=i===0?Q:a**BigInt(i)/(Q**BigInt(i-1)*fac[i]);
   if(i%4===0)c+=term;if(i%4===1)s+=term;if(i%4===2)c-=term;if(i%4===3)s-=term;
 }return [c,s];
});
const nearest=x=>x>=0n?(x+Q/2n)/Q:-((-x+Q/2n)/Q);
const B=F.map(row=>row.map(x=>x.map(BigInt)));
for(let f=0;f<=52;f++){
 const n=24,R=Array.from({length:2*n},()=>Array(2*n).fill(0n));
 for(let a=0;a<n;a++)for(let b=a;b<n;b++){
   let x=0n,y=0n;for(let j=0;j<G;j++){const [u,v]=roots[f*j%G],c=B[a][b][j];x+=c*u;y+=c*v;}
   x=nearest(x)-(a===b?140048n:0n);y=a===b?0n:nearest(y);
   R[a][b]=R[b][a]=R[a+n][b+n]=R[b+n][a+n]=x;
   R[a+n][b]=R[b][a+n]=y;R[a][b+n]=R[b+n][a]=-y;
 }
 let div=1n;
 for(let k=0;k<48;k++){
   const p=R[k][k];if(p<=0n)throw Error('nonpositive '+f+'/'+k);
   for(let i=k+1;i<48;i++)for(let j=i;j<48;j++){
    const z=p*R[i][j]-R[i][k]*R[k][j];if(z%div)throw Error('Bareiss exactness');R[i][j]=R[j][i]=z/div;
   }
   div=p;
 }
}
const cut=Array.from({length:p},(_,k)=>{const cnt=Array(4).fill(0);for(let r=0;r<4;r++)for(let j=0;j<10;j++)cnt[r]+=pop(col[k][10*r+j]);return 315*cnt.reduce((a,b)=>a+b,0)-2*(cnt[0]*cnt[2]+cnt[1]*cnt[3]);}).sort((a,b)=>b-a);
const cert=[];
for(const t of [79,80,81]){
 const m=2*t,Npairs=2*315*315, slack=cut.slice(0,m).reduce((a,b)=>a+b,0)-t*Npairs;
 const upper=4*t*slack,lower=140000*m;
 if(upper>=lower||slack<0)throw Error('cut certificate');cert.push({t,m,slack,upper,lower});
}
console.log(cert);

const bank=[2,18,24,27,31,47,57,58,78,79,119,146,158,184,193,207,226,227,230,240,251,262,272,273,285,291,296,328,329,342,360,363,371,398,399,428,444,451,453,461,483,492,496,513,570,595,611,622,644,656,662,664,669,675,680,706,711,716,722,724,736,746,792,815,862,864,883,909,911,914,916,930,932,948,961,971,982,986,990,996,1000,1002,1015,1029,1051,1059,1066,1069,1086,1106,1127,1154,1173,1176,1207,1209,1225,1242,1244,1250,1271,1273,1274,1280,1286,1307,1316,1328,1336,1378,1382,1390,1402,1414,1422,1452,1455,1458,1466,1474,1483,1502,1504,1515,1517,1527,1534,1536,1546,1551,1572,1575,1588,1617,1622,1623,1629,1653,1674,1703,1729,1760,1782,1812,1824,1841,1855,1856,1862,1869,1906,1908,1917,1921,1945,1973,1993,2011,2021,2024,2030,2033,2046,2092,2096,2131,2142,2152,2154,2171,2180,2193,2204,2212,2219,2227,2231,2246,2252,2255,2266,2269,2275,2298,2306,2312,2317,2327,2338,2358,2380,2403,2416,2418,2428,2442,2456,2463,2465,2466,2473,2491,2493,2513,2518],required=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961];
if(bank.length!==205||new Set(bank).size!==205||required.some(k=>!bank.includes(k)))throw Error('inventory');
const packed=Array.from({length:N},()=>new Uint32Array(7));
for(let i=0;i<N;i++)for(let j=0;j<bank.length;j++){const r=i%4,k=i>>2,a=bank[j];if(col[a][10*r+(k>>5)]>>>(k&31)&1)packed[i][j>>5]|=1<<(j&31);}
const rect=[0,Infinity,Infinity,Infinity];
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if((j-i)%4){
 let h=0;for(let k=0;k<7;k++)h+=pop(packed[i][k]^packed[j][k]);const r=(j-i)%4;rect[r]=rect[4-r]=Math.min(h,rect[r],rect[4-r]);
}
if(rect.join()!=='0,70,79,70')throw Error('205-bank');
{const p=274177,o=128,L=64;
const keep=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026];
function pow(a,n,m){let z=1%m;for(;n;n=Math.floor(n/2),a=a*a%m)if(n%2)z=z*a%m;return z;}
const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;

const rows=[];for(let j=0;j<64;j++){const n=j+8,a=pow(2,pow(2,n-1,o),p),c=pow(2,2*n+3,p),F=(a*a+1)%p,R=new Uint32Array(Math.ceil(p/32));for(let i=0,x=a+1;i<p;i++,x+=c){if(x>=p)x-=p;if(sq[(x*x%p-F+p)%p])R[i>>5]|=1<<(i&31);}rows.push(R);}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}

 const dist=[Infinity,Infinity,Infinity,Infinity], mins=[Infinity,Infinity];
 for(let i=0;i<64;i++)for(let j=i+1;j<64;j++)if((i>>2)!==(j>>2)){
  let d=0;for(let k=0;k<rows[i].length;k++)d+=pop(rows[i][k]^rows[j][k]);const r=(j-i)%4;
  dist[r]=Math.min(d,dist[r]);dist[(4-r)%4]=Math.min(d,dist[(4-r)%4]);
 }
 if(dist.join()!=='136802,136758,136722,136758'||dist.some((x,i)=>x+rect[i]<136801))throw Error('CRT lift');
}
console.log({smallBank:bank.length,rect,total:274176+bank.length});
