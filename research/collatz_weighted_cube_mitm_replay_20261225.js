// Exact weighted binary cube meet-in-middle, with literal physical h and suffix tests.
// Usage: node file.js s delta [depth]; default s=29,delta=0,depth=29.
const S=10n**100n;function I(c){let a=0n;for(let i=0n;i<260n;i++){let m=2n*i+1n;a+=2n*S/(m*c**m)}return[a,a+261n]}
const [l2,u2]=I(3n),[l3,u3]=I(2n),U=[49373105075258054570781n,31150961018190238869556n],V=[2727782575569043909543559n,1721039188200292347893905n],X=2n**86n,d=Number(process.argv[4]??29),M=8n**BigInt(d),P9=9n**BigInt(d);
function egcd(a,b){let x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y]}return x}
let inv9=(egcd(9n,M)%M+M)%M,gs=[],ls=[],inv=inv9;
for(let i=0;i<d;i++){gs[i]=(M-(8n**BigInt(i)*inv)%M)%M;ls[i]=8n**BigInt(i+1)*9n**BigInt(d-i-1);inv=inv*inv9%M}
function make(l,r){let v=[[0n,0n]];for(let i=l;i<r;i++){let nv=[];for(let [h,N] of v){nv.push([h,N+ls[i]],[(h+gs[i])%M,N])}v=nv}return v}
let left=make(0,Math.floor(d/2)),right=make(Math.floor(d/2),d).sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);
let RM=3**12,RMb=BigInt(RM),W12=new Uint32Array(RM),Q12=4n**12n,Q16=4n**16n,M16=3n**16n;
function greedy(x,B){let w=0,p=1;for(let i=0;i<B;i++){if(x%3===1){x=(4*x-1)/3;w*=4;p*=3}else{x*=2;w=4*w+2*p;p*=2}}return w}
for(let i=0;i<RM;i++)W12[i]=greedy(i,12);
function run(z,delta=0n){
let a=z+1n,b=2n*z+1n,L=a*U[0]+b*V[0],K=a*U[1]+b*V[1],g=L*l2-K*u3,G=L*u2-K*l3;
if(g<=0n||delta<0n||delta>=8n)throw Error("invalid gap or shift");
let cap=(8n-delta)*(S+g)/g-7n,lo=(X+6n)/2n,hi=(cap+5n)/2n;
let scale=4n*P9*S*(S+g),coeff=4n*P9*S*g,cons=(S-G)*(S+g);
let R=right.length,tree=Array(2*R);
for(let j=0;j<R;j++)tree[R+j]=2n*coeff*right[j][0]+cons*right[j][1];
for(let j=R-1;j>=1;j--)tree[j]=tree[2*j]<tree[2*j+1]?tree[2*j]:tree[2*j+1];
let visited=0,pre=0,leaf12=0,leaf16=0,mx=0,ex=null;
function search(idx,l,r,ql,qr,budget,hbase,Nbase){if(r<=ql||l>=qr||tree[idx]>budget)return;visited++;if(r-l===1){pre++;let [br,bN]=right[l],h=hbase+br,N=Nbase+bN,x=2n*h-5n,E=budget-tree[idx];let xend=x+delta; if(BigInt(W12[Number(xend%RMb)])*scale>E*Q12)return;leaf12++;if(BigInt(greedy(Number(xend%M16),16))*scale>E*Q16)return;leaf16++;let yy=P9*h+P9-M-N/8n;if(yy%M)throw Error("address");yy/=M;let j=d;while(yy%8n===0n||yy%8n===7n){let bit=yy%8n===7n?1n:0n;yy=(9n*yy+bit)/8n;j++}if(j>mx){mx=j;ex=String(x)}return}let m=(l+r)/2;search(2*idx,l,m,ql,qr,budget,hbase,Nbase);search(2*idx+1,m,r,ql,qr,budget,hbase,Nbase)}
function lower(x){let l=0,r=R;while(l<r){let m=(l+r)>>1;if(right[m][0]<x)l=m+1;else r=m}return l}
for(let [ar,aN] of left){for(let sh=-1n;sh<=hi/M;sh++){let hbase=ar+sh*M,ql=lower(lo-hbase),qr=lower(hi-hbase+1n);if(ql===qr)continue;let budget=(8n-delta)*scale-2n*coeff*(hbase+1n)-cons*aN;search(1,0,R,ql,qr,budget,hbase,aN)}}
return {z:String(z),delta:String(delta),depth:d,visited,prefixOnly:pre,W12:leaf12,W16:leaf16,maxRise:mx,example:ex};
}
console.log(JSON.stringify(run(BigInt(process.argv[2]??29),BigInt(process.argv[3]??0))));
