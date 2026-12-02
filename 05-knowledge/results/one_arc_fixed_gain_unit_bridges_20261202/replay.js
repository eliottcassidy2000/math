'use strict';
const ok=(p,msg)=>{if(!p)throw Error(msg);};
const w=d=>d===1?2n:1n<<BigInt(d-1);
const inv=b=>b.reduce((z,x,i)=>z+(x?0n:b.slice(0,i).reduce((y,t,j)=>y+(t?w(i-j):0n),0n)),0n);
function row(x,n){return Array.from({length:n},(_,i)=>x>>i&1);}
function dp(b,cycle){
 const a=b.length,n=a+1,M=1<<n,v=new Float64Array(M*n);
 const arc=(i,j)=>i===a?!!b[j]:j===a?!b[i]:i<j;
 if(cycle)v[(1<<a)*n+a]=1;else for(let i=0;i<n;i++)v[(1<<i)*n+i]=1;
 for(let s=1;s<M;s++)for(let i=0;i<n;i++)if(v[s*n+i]){
  for(let j=0;j<n;j++)if(!(s&(1<<j))&&arc(i,j))v[(s|(1<<j))*n+j]+=v[s*n+i];
 }
 let r=0;for(let i=0;i<n;i++)if(!cycle||(i!==a&&arc(i,a)))r+=v[(M-1)*n+i];
 return BigInt(r);
}
const bits=u=>u===0n?[]:[...u.toString(2)].map(Number);
function F(u){return u===0n?0n:F(u/2n)+(u%2n?0n:u/2n+(u/2n)%2n);}
function sqrt(x){let a=0n,b=1n;while(b*b<=x)b*=2n;while(b-a>1n){const c=(a+b)/2n;if(c*c<=x)a=c;else b=c;}return a;}
function fork(x,sgn){const t=y=>y%2n?(3n*y+sgn)/2n:y/2n;return t(t(x));}
for(let u=0n;u<=255n;u++){
 const p=bits(u),q=p.slice().reverse().map(z=>1-z),g=98n+126n*u,h=28n+36n*u;
 ok(inv(p)===F(u),'digit recurrence');
 for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<2;c++){
  const x=211^(a?144:0)^(b?96:0)^(c?16:0),core=row(x,9),word=[...p,...core,...q];
  const R=core.reduce((s,d)=>2n*s+BigInt(d),0n);
  const H=1n+inv(word),base=512n*u*u+706n*u+241n+2n*F(u);
  ok(H===base+BigInt(a)*g+BigInt(b)*h+2n*BigInt(c),'height formula');
  ok(H===1n+inv(core)+2n*F(u)+512n*u*u+u*(511n-BigInt(x)+R),'padding identity');
  if(u<=1n)ok(dp(word,false)===H&&dp(word,true)===1n,'independent subset DP');
  if(u>0n)ok((sqrt(2n*H)-22n)/32n===u,'height inverse');
  if(u%2n){
   const h0=base+2n*BigInt(c);
   for(const s of [-1n,1n]){
    const scaled=(c===0)===(s===1n)?9n:3n;
    ok(4n*(fork(H,s)-fork(h0,s))===scaled*(BigInt(a)*g+BigInt(b)*h),'signed fork');
   }
  }
 }
}
for(let n=4;n<=10;n++){
 const M=1<<(n-3),tab=Array.from({length:M},(_,x)=>Number(1n+inv(row(1+2*x,n-1))));
 let match=0;
 for(let x=0;x<M;x++)for(let c=1;c<M;c*=2)if(tab[x^c]===tab[x]+2){
  const options=[];for(let a=1;a<M;a++)if(a!==c&&tab[x^a]!==tab[x]&&tab[x^a^c]===tab[x^a]+2)options.push(a);
  for(let i=0;i<options.length;i++)for(let j=0;j<i;j++){
   const a=options[i],b=options[j];if((a^b)===c)continue;
   if(tab[x^a^b]!==tab[x^a]+tab[x^b]-tab[x])continue;
   if(tab[x^a^b^c]===tab[x^a^b]+2)match++;
  }
 }
 ok(match===(n===10?16:0),'minimal-order census: '+n+' '+match);
}
console.log('Independent DP at U=0,1, all eight corners through U=255, and exact minimality census passed.');
