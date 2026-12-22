
function pop(n){let c=0;while(n){n&=n-1;c++}return c}
function lowValid(par){let q=M=>{let r=0;for(let j=0;j<8;j++)if((j&M)===M)r^=par>>j&1;return r}; // row indices are zero-bit vectors, subset M
return ![[2,1,0],[4,3,2],[3,2,1],[5,4,3],[6,5,4]].some(([l,m,r])=>!q(l)&&q(m)&&!q(r))}
const pol={F:{},R2:{},R3:{}};
for(let state=0;state<3**8;state++){let p=state,mask=0,par=0,a=0,b=0;for(let i=0;i<8;i++){let v=p%3;p=Math.floor(p/3);if(v)mask|=1<<i;if(v===1){par|=1<<i;a++}if(v===2)b++}if(!lowValid(par))continue;
let pairs=0;for(let i=0;i<8;i++)if(mask>>i&1)pairs|=1<<(i&3);let r=pop(pairs),type=r>=3?'R3':r===2&&(pairs===3||pairs===12)?'R2':'F';let key=a+','+b;pol[type][key]=(pol[type][key]??0)+1;}

function coeff(t,a,b){let dp=Array(t+1).fill(0n);dp[0]=1n;for(let i=0;i<a+b;i++){let next=Array(t+1).fill(0n);for(let j=0;j<=t;j++)if(dp[j])for(let m=i<a?1:2;j+m<=t;m+=2){let bin=1n;for(let q=1;q<=m;q++)bin=bin*BigInt(j+q)/BigInt(q);next[j+m]+=dp[j]*bin}dp=next}return dp[t]}
function ct(t){let a={};for(let [typ,p]of Object.entries(pol))a[typ]=Object.entries(p).reduce((s,[k,c])=>{let[a,b]=k.split(',').map(Number);return s+BigInt(c)*coeff(t,a,b)},0n);return a}

function cformula(t){if(t===0)return {F:1n,R2:0n,R3:0n};let u=2n**BigInt(t),v=u*u,w=v*u;if(t%2===0)return {F:(23n*v-24n*u)/8n,R2:v/2n-2n*u,R3:(7n*w-48n*v+80n*u)/16n};return {F:5n*(v-u)/2n,R2:7n*(v-2n*u)/8n,R3:(37n*w-210n*v+272n*u)/64n}}
for(let t=0;t<=30;t++){let a=ct(t),b=cformula(t);for(let z of ['F','R2','R3'])if(a[z]!==b[z])throw Error('coef '+[t,z,a[z],b[z]])}
function A(t,k){let c=cformula(t),u=2n**BigInt(t),L=BigInt(k-3),v=c.F*u**L;if(c.R2)v+=c.R2*(3n*u/4n)**L;if(c.R3)v+=c.R3*(7n*u/8n)**L;return v}
function mob(t){let m=new Map,fac=n=>Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n);function rec(i,S){if(i===t){let o=S.filter(x=>x%2).length,e=S.length-o,u=S.reduce((v,b)=>v*((b%2)?1n:-1n)*fac(b-1),1n);let k=o+','+e;m.set(k,(m.get(k)??0n)+u);return}for(let j=0;j<S.length;j++){S[j]++;rec(i+1,S);S[j]--}S.push(1);rec(i+1,S);S.pop()}rec(0,[]);return {m,fac:fac(t)}}
function count(t,k){let {m,fac}=mob(t),n=2n**BigInt(k);let a=0n;for(let[key,c]of m){let[o,e]=key.split(',').map(Number);a+=c*n**BigInt(e)*A(o,k)}if(a%fac)throw Error('integral');return a/fac}
for(let t=1;t<=8;t++)console.log('t',t,Array.from({length:8},(_,i)=>count(t,i+3).toString()));

function brute(k,t){let n=1<<k,Z=Array.from({length:n},(_,x)=>{let b=0n;for(let y=x;y<n;y=(y+1)|x)b|=1n<<BigInt(y);return b}),all=(1n<<BigInt(n))-1n,inter=all^1n^(1n<<BigInt(n-1));let pin=0n;for(let i=0;i<n;i++)if(pop(i)>=k-2)pin|=1n<<BigInt(i);let ct=0n;function rec(x,h,r){if(!r){let fill=h|(~pin&all);if(!((h&pin)&~(fill<<1n)&~(fill>>1n)&inter))ct++;return}for(let i=x;i<=n-r;i++)rec(i+1,h^Z[i],r-1)}rec(0,0n,t);return ct}
for(let k=3;k<=5;k++)for(let t=1;t<=Math.min(5,1<<k);t++){let c=brute(k,t),d=count(t,k);if(c!==d)throw Error('mismatch '+[k,t,c,d])}console.log('brute verified')
