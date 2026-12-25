// Physical mixed-rise address census. Usage: node file.js lowExp highExp depth
// Exact half-chart matching, no loss budget, no random seed premise.
const low=BigInt(process.argv[2]??86),high=BigInt(process.argv[3]??96),d=Number(process.argv[4]??36),M=8n**BigInt(d),P9=9n**BigInt(d),lo=(2n**low+6n)/2n,hi=(2n**high+5n)/2n;
if(hi>=M)throw Error("Choose depth with 8^d above the physical h-band");
function egcd(a,b){let x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y]}return x}
let inv9=(egcd(9n,M)%M+M)%M,gs=[],ls=[],inv=inv9;
for(let i=0;i<d;i++){gs[i]=(M-(8n**BigInt(i)*inv)%M)%M;ls[i]=8n**BigInt(i+1)*9n**BigInt(d-i-1);inv=inv*inv9%M}
function make(l,r){let v=[[0n,0n]];for(let i=l;i<r;i++){let nv=[];for(let [h,N] of v){nv.push([h,N+ls[i]],[(h+gs[i])%M,N])}v=nv}return v}
let left=make(0,Math.floor(d/2)),right=make(Math.floor(d/2),d).sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0),R=right.length;
function lower(x){let l=0,r=R;while(l<r){let m=(l+r)>>1;if(right[m][0]<x)l=m+1;else r=m}return l}
let count=0,mx=d,example=null,hist={},processed=0;
for(let [ar,aN] of left){for(let sh=-1n;sh<=0n;sh++){let hbase=ar+sh*M,ql=lower(lo-hbase),qr=lower(hi-hbase+1n);for(let j=ql;j<qr;j++){let [br,bN]=right[j],h=hbase+br,N=aN+bN,x=2n*h-5n;let yy=P9*h+P9-M-N/8n;if(yy%M)throw Error("address");yy/=M;
let k=d;while(yy%8n===0n||yy%8n===7n){let bit=yy%8n===7n?1n:0n;yy=(9n*yy+bit)/8n;k++;if(k>500)throw Error("unexpected long rise")}
count++;hist[k]=(hist[k]||0)+1;if(k>mx){mx=k;example=String(x)}
}}processed++;if(processed%65536===0)console.log(JSON.stringify({processed,count,mx,example}))}
console.log(JSON.stringify({low:String(low),high:String(high),d,count,mx,example,hist}));
