'use strict';
const ok=(p,m)=>{if(!p)throw Error(m);};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(x,m)=>(x%m+m)%m;
const r=[126,28,80,20,64,30,42],Q=33;
const flip=r=>{let s=r.slice();s[3]^=1<<6;s[6]^=1<<3;return s;};
function dp(R,cycle=false){
 const n=R.length,m=1<<n,a=n-1,E=new Int32Array(m*n),h=new Int32Array(m);h[0]=1;
 if(cycle)E[(1<<a)*n+a]=1;else for(let i=0;i<n;i++)E[(1<<i)*n+i]=1;
 for(let s=1;s<m;s++)for(let i=0;i<n;i++)if(E[s*n+i]){
  h[s]+=E[s*n+i];
  for(let v=R[i]&~s;v;v&=v-1){const j=31-Math.clz32(v&-v);E[(s|1<<j)*n+j]+=E[s*n+i];}
 }
 return {h,E,H:h[m-1],cycles:R.reduce((z,x,i)=>z+(x>>a&1)*E[(m-1)*n+i],0)};
}
function core(R){
 const {h,E}=dp(R),m=1<<R.length;
 let l=0,o=0,c=0;
 for(let s=1;s<m;s++)for(let i=0;i<R.length;i++)if(Q&s&(1<<i)){
  const z=E[s*R.length+i]*h[(m-1)^s];l+=z;
  if(s.toString(2).replace(/0/g,'').length%2)o+=z;
  if(s===m-1)c+=E[s*R.length+i];
 }
 return [dp(padded(R,0)).H,h[m-1],l,o,c];
}
function padded(R,U){
 const b=U===0?[]:[...U.toString(2)].map(Number),k=b.length,n=k+R.length,a=n;
 const S=Array(n+1).fill(0);
 for(let i=0;i<k;i++){
  for(let j=i+1;j<n;j++)S[i]|=1<<j;
  if(b[i])S[a]|=1<<i;else S[i]|=1<<a;
 }
 for(let i=0;i<R.length;i++){
  S[k+i]=R[i]<<k;
  if(Q>>i&1)S[k+i]|=1<<a;else S[a]|=1<<(k+i);
 }
 return S;
}
ok(core(r).join(',')==='37,23,71,47,1'&&core(flip(r)).join(',')==='39,23,71,47,1','cut signatures');
function F(n){const x=Math.floor(n/2);return n===0?0:F(x)+(n%2?0:x+x%2);}
const P=u=>37+23*F(u)+71*u+23*(u%2);
for(const u of [36,37,72,75]){
 const b=u.toString(2).length,A=(1<<(b-2))|(1<<(b-5)),B=(1<<(b-3))|(1<<(b-4)),h=P(u),g=P(u^A)-h,j=P(u^B)-h;
 for(let a=0;a<2;a++)for(let t=0;t<2;t++)for(let c=0;c<2;c++){
  const R=padded(c?flip(r):r,u^(a?A:0)^(t?B:0));
  ok(dp(R).H===h+a*g+t*j+2*c&&dp(R,true).cycles===1,'literal protected cube');
 }
}
function inverse(H){
 let B=2,d=1;while(B*B<H){B*=2;d++;}
 const out=[];
 for(let b=0;b<B;b++){
  let r=0;for(let i=0;i<d;i++)r=2*r+(b>>i&1);
  const a=71*B+23*(B-1-r),Y=H-37-23*F(b)-71*b-23*(b&1);
  if(Y<0)continue;
  const t=Math.floor(Y/a);
  if(a*t+23*(F(t)+Number(b<B/2)*(t&1))===Y)out.push(t*B+b);
 }
 return out;
}
const allowed=u=>u.toString(2).length>=6&&u.toString(2).startsWith('10010');
for(let u=0;u<=1000;u++)ok(inverse(P(u)).includes(u),'exact inverse');
ok(inverse(3329).some(allowed)&&!inverse(3331).some(allowed),'exact lower/upper distinction');
function rotary(M,H,p,S){
 const [H0,h,L,C]=S;
 let m=M,a=0;while(m%2===0){m/=2;a++;}
 const j=gcd(h,m),g=gcd(L,j),good=mod(H-H0-C*p,g)===0&&(M%2===1||H%2===1);
 if(!good)return null;
 let ell=1,v=2%m;
 while(ell<a||v!==1%m||2**ell<m){ell++;v=2*v%m;}
 const b=2**ell, mult=p===1?1:2;
 let x=0;while(mod(H-H0-C*p-L*mult*(18*b+x),j)!==0)x++;
 ok(x<b,'free digits fit');
 const Mbig=BigInt(M),hgt=(u,f,p)=>mod(H0+h*Number(f%Mbig)+L*Number(u%Mbig)+C*p,M);
 let u=BigInt(18*b+x),f=BigInt(F(18*b+x));
 const power=1n<<BigInt(ell);
 u=u*power+power-1n;
 for(let i=0;i<M;i++){
  let xx=p===1?u:2n*u,ff=p===1?f:f+u+1n;
  if(hgt(xx,ff,p)===H)return [xx,ff];
  f+=(power-1n)*u+1n;u=u*power*power+power-1n;
 }
 throw Error('congruence loop missed');
}
function direct(U){
 let sum=0n;for(;U;U>>=1n)if(!(U&1n))sum+=(U>>1n)+(U>>1n&1n);
 return sum;
}
const sigs=[[37,23,71,23],[15,9,27,9]];
for(const s of sigs)for(let m=1;m<=40;m++)for(let h=0;h<m;h++)for(let p of [0,1]){
 const got=rotary(m,h,p,s);
 let q=m;while(q%2===0)q/=2;
 const g=gcd(gcd(s[1],s[2]),q);
 const want=mod(h-s[0]-s[3]*p,g)===0&&(m%2===1||h%2===1);
 ok(Boolean(got)===want,'exact residue characterization');
 if(got)ok(Number(got[0]&1n)===p&&got[0].toString(2).startsWith('10010')&&direct(got[0])===got[1],'integer recurrence after the modular construction');
}
console.log('Exact cut and protected moves; 1001 inverse targets; all residue classes through modulus 40 on both rails.');
