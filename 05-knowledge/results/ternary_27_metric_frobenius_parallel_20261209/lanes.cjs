"use strict";
const eq=(a,b,m)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(m+": "+JSON.stringify([a,b]));};
const mod=(n,m)=>(n%m+m)%m;
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const G=[[127n,-1552n],[-1456351543997298815477479n,2309684611791092143448404n],[16355545849755248835041073078440391248636709218471n,21774668369095421353702165740643740714437630312164n]];
const beta=G.reduce(mul,[1n,0n]);
eq(beta.map(String),[String(1n),String(1n<<256n)],"F9 packets");
eq(G.map(([a,b])=>String(a*a+b*b)),["2424833","7455602825647884208337395736200454918783366342657",String(((1n<<512n)+1n)/(2424833n*7455602825647884208337395736200454918783366342657n))],"F9 rational factors");
const v2=x=>{let k=0;while(x%2n===0n){k++;x/=2n;}return k;};
eq(G.map(x=>v2(x[1])),[4,2,2],"phase layer data");
const orientation=m=>G.map(([a,b],j)=>[a,(m>>j&1)?-b:b]).reduce(mul,[1n,0n]);
const phase=([a,b],M)=>{a=mod(a,M);b=mod(b,M);for(let t=0n;t<M;t++)if(mod(a*t,M)===b)return Number(t<M-t?t:M-t);};
eq([16n,32n,64n].map(M=>[0,1,2,3].map(m=>phase(orientation(m),M))),[[0,0,8,8],[0,0,8,8],[0,32,24,8]],"sharp F9 angular precision");
function oct(n){return (2*n*n*n+n)/3;}
function test(p){
 const q=4*p,B=(p*p*p+5*p)/2,r=new Uint8Array(q);
 for(let j=1;3*j<=2*p;j++)r[(B+oct(j))%q]=1;
 const out=[];
 for(const k of [1,3,5]){
  let last=-1,first=-1,m=0,count=0;
  for(let i=0;i<q;i++){
    let ok=1;for(let j=0;j<k;j++)ok&=r[(i+j)%q];
    if(!ok)continue;
    if(first<0)first=i;
    if(last>=0)m=Math.max(m,i-last);
    last=i;count++;
  }
  out.push([count,count?Math.max(m,first+q-last):q]);
 }
 return out;
}
eq([101,1009,10007,100003].map(test),[[[61,25],[2,281],[0,404]],[[630,44],[14,1229],[0,4036]],[[6158,56],[147,1571],[0,40028]],[[61397,73],[1463,2630],[31,71656]]],"positive Pollock port coverage");
console.log("PASS: F9 six-bit phase saturation, and exact cyclic Pollock-template gaps.");

function edits(g){
 if(g<=1)return 0;
 for(let s=0;s<g;s++){
   const h=4*s*(g-s),n=4*(s+1)*(g-s-1),v=g*(g-1);
   if(h>=v)return 2500*s;
   if(h<v&&n>=v)return 2500*s+Math.ceil(2500*(v-h)/(n-h));
 }
 throw Error("missing inverse");
}
let best=1e9,minima=[];
for(let i=0;i<=15;i++)for(let j=i;j<=15;j++){const k=15-i-j;if(k<j)continue;const e=edits(i)+edits(j)+edits(k);
 if(e<best){best=e;minima=[[i,j,k]];}else if(e===best)minima.push([i,j,k]);
}
eq([best,minima],[10625,[[4,4,7]]],"exact coset repair bound");
function plus(a,b){let m=0,k=1;for(let i=0;i<3;i++){m+=k*((a%3+b%3)%3); a=Math.floor(a/3);b=Math.floor(b/3);k*=3;}return m;}
function minus(a){return plus(a,a);}
function prod(a,b){const va=[a%3,Math.floor(a/3)%3,Math.floor(a/9)],vb=[b%3,Math.floor(b/3)%3,Math.floor(b/9)],w=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)w[i+j]+=va[i]*vb[j];for(let j=4;j>=3;j--){w[j-3]+=w[j];w[j-2]+=w[j];}return w[0]%3+3*(w[1]%3)+9*(w[2]%3);}
const square=new Set(Array.from({length:26},(_,i)=>prod(i+1,i+1)));
const cube=[0,1,3,4,9,10,12,13];
const rows=cube.map(x=>cube.reduce((s,y,j)=>s+(+square.has(plus(y,minus(x)))<<j),0));
eq(rows,[222,188,120,224,232,193,130,4],"one explicit F9 Paley port board");
const dp=Array.from({length:256},()=>Array(8).fill(0));for(let i=0;i<8;i++)dp[1<<i][i]=1;
for(let m=1;m<256;m++)for(let i=0;i<8;i++)if(m>>i&1)for(let j=0;j<8;j++)if(!(m>>j&1)&&(rows[i]>>j&1))dp[m|1<<j][j]+=dp[m][i];
eq(dp[255].reduce((a,b)=>a+b,0),293,"Paley cube Hamiltonian paths");
console.log("PASS: 10,625 coset chart edit lower bound; standard eight-port Paley cube.");
