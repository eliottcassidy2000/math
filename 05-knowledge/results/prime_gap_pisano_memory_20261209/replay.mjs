// node replay.mjs
const ck=(x,s)=>{if(!x)throw Error(s);};
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a*b/gcd(a,b);
function per(m){let a=0,b=1,i=0;do{[a,b]=[b,(a+b)%m];i++;}while(a||b!==1);return i;}
for(const [m,p,l] of [[30,120,120],[60,120,120],[90,120,360],[150,600,600],[210,240,1680],[420,240,1680],[630,240,5040],[1050,1200,8400],[1470,1680,11760]])
 ck(per(m)===p&&lcm(m,p)===l,"period "+m);
function mat(n,m){let a=0,b=1;for(let i=0;i<n;i++)[a,b]=[b,(a+b)%m];return [b,a,a,(b-a+m)%m];}
for(const [p,j,v] of [[2,3,[3,2,2,1]],[3,8,[7,3,3,4]],[5,20,[21,15,15,6]],[7,16,[29,7,7,22]]])
 ck(per(p)===j&&per(p*p)===p*j&&eq(mat(j,p*p),v),"prime square "+p);
ck(eq(mat(240,49),[29,7,7,22]),"shared 7-adic phase");
const wh=w=>Array.from({length:w},(_,i)=>i).filter(i=>gcd(i,w)===1);
function gapPoly(W,d){
 const out={};for(const a of wh(W)){
   const b=a+d,v=(a%10===3&&b%10===7)-(a%10===7&&b%10===3);
   if(!v||gcd(b,W)>1)continue;
   let k=0;for(let c=a+1;c<b;c++)if(gcd(c,W)===1)k++;
   out[k]=(out[k]||0)+v;
 }
 return out;
}
for(const [W,P,Q] of [[10,{0:1},{2:-1}],[30,{0:1},{1:-2}],[210,{0:5},{0:-2,1:-8}],[2310,{0:45},{0:-26,1:-64}]])
 ck(eq(gapPoly(W,4),P)&&eq(gapPoly(W,6),Q),"gap wheel "+W);
const N=2_000_000,s=new Uint8Array(N+1);for(let p=2;p*p<=N;p++)if(!s[p])for(let i=p*p;i<=N;i+=p)s[i]=1;
const A=[],D=[1,3,7,9],hist={};let last=0;
for(let p=3;p<=N;p++)if(p!==5&&!s[p]){
 A.push(D.indexOf(p%10));
 const a=last%10,b=p%10,x=(a===3&&b===7)-(a===7&&b===3);
 if(x)hist[p-last]=(hist[p-last]||0)+x;last=p;
}
ck(A.length===148931&&hist[4]===4874&&hist[6]===-7372&&hist[14]===3254&&hist[16]===-1468&&hist[24]===2109,"prime gaps");
let x=0;for(const [g,y] of Object.entries(hist)){x+=y;if(+g>=24)ck(x>0,"long cutoff");}
ck(x===747&&Math.max(...Object.keys(hist).map(Number))===114,"whole word");
function cert(d){
 const den=BigInt(d),num=den-1n,K=10n**12n,R=[0n,0n,0n,0n],C=D.map(()=>D.map(()=>0n));
 function step(a){for(let j=0;j<4;j++)R[j]=num*R[j]/den;R[a]+=K;}
 for(let i=A.length-1;i>=0;i--)step(A[i]);
 for(let i=A.length-1;i>=0;i--){const a=A[i];for(let b=0;b<4;b++)C[a][b]+=R[b];step(a);}
 const f=(a,b)=>Number(C[a][b]-C[b][a])/Number(den*den*K);
 return [f(1,2),(f(0,2)+f(1,3))/2,(f(1,3)-f(0,2))/2];
}
const [a,b]=[cert(100),cert(200)];
ck(a[0]>.005&&b[0]<-.005&&[a,b].every(([x,y,z])=>y>Math.abs(x)+Math.abs(z)+1e-5),"certified reversal");
console.log({hist,a,b});
