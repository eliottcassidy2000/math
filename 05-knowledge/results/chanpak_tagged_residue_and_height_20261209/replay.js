// node replay.js

const assert=(b,s)=>{if(!b)throw Error(s)};
const md=(x,q)=>(x%q+q)%q;
const pow=(x,e,q)=>{let a=1%q;for(;e;e=Math.floor(e/2),x=x*x%q)if(e%2)a=a*x%q;return a};
const d2=m=>{let x=1;while(!(m%2)){x*=2;m/=2}return x};
function primePowers(m){let z=[]; for(let p=3;p<=m;p+=2)if(m%p===0){let q=1;while(m%p===0){q*=p;m/=p}z.push([p,q]);}return z;}
function ord(o){if(o===1)return 1; let t=1,x=2%o;while(x!==1){x=x*2%o;t++;}return t;}
function solver(m){
 const d=d2(m),o=m/d,t=ord(o),r=Math.log2(d);
 const bits=(n)=>{let q=[];for(let e=0;n;n=Math.floor(n/2),e++)if(n%2)q.push(e);return q;};
 const append=(list,c,n,len=1,minimum=0)=>{
  let pos=Math.max(minimum,r+1,(list.at(-1)??-1)+r+2);
  for(let k=0;k<n;k++){while(md(pos-c,t))pos++;for(let j=0;j<len;j++)list.push(pos+j);pos+=len+r+1;}
 };
 const chart=(slots,q,rhs)=>{
  for(const k of slots){const [e,f]=k===3?[0,0]:[k,md(-3-k,t)];
   const a=pow(2,e,q),b=pow(2,f,q),i2=(q+1)/2;
   for(let x=0;x<q;x++)for(let y=0;y<q;y++){
    const D=i2*(x*(x-1)/2+y*(y-1)/2);
    if(md(57*a*x+78*b*y+120*a*b*x*y-15*D-rhs,q)===0)return [k,x,y];
   }
  }throw Error('chart search');
 };
 const crt=(data)=>{for(let a=0;a<o;a++)if(data.every(([q,x])=>md(a-x,q)===0))return a;throw Error('crt');};
 function read(U,q=m){
  let A=0,C=0,W=0,last=null;
  for(const u of U){A=md(A+pow(2,u,q),q);if(last!==null){let gap=u-last;W=md(W*pow(2,gap,q)+pow(2,gap-1,q),q);C=md(C+W+(gap===1),q);}last=u;}
  return [A,C];
 }
 const value=(U,V,sign)=>{let [a,c]=read(U),[b,e]=read(V);return md(41+2*sign+57*a+78*b+120*a*b-15*(c+e),m);};
 function dyad(A,rhs,min=0){
  if(d===1)return;
  let mask=0;while(md(o*mask-rhs,d))mask++;
  assert(mask%2===0,'parity packet');
  for(const bit of bits(mask)){
   let pos=Math.max(min,r+1,(A.at(-1)??-1)+r+2);
   for(let i=0;i<o;i++){
     while(md(pos,t))pos++;
     A.push(pos,pos+bit+1);
     pos+=bit+1+r+2;
   }
  }
 }
 function seed(y){
  const sign=o%3===0&&y%3===1?1:0, h=41+2*sign, Z=primePowers(o), U=[],V=[];
  const sols=Z.map(([p,q])=>chart(p===3?[3]:[0,1,2],q,y-h));
  for(let k=0;k<4;k++){
   const cnt=j=>crt(Z.map(([,q],i)=>[q,sols[i][0]===k?sols[i][j]:0]));
   append(U,k===3?0:k,cnt(1));append(V,k===3?0:md(-3-k,t),cnt(2));
  }
  // dyadic packet contributes only -30 n in the Hamiltonian count.
  if(d>1){let want=0;while(md(h-15*want-y,d))want++;dyad(U,want);}
  assert(value(U,V,sign)===md(y,m),'seed residue '+m+':'+y);
  return {U,V,sign};
 }
 function correct(u,W){
  const V=[], q0=primePowers(o).find(([p])=>p===3)?.[1]??1;
  const target=md(-read(W)[1],m), inv=n=>{for(let k=0;k<o;k++)if(md(n*k,o)===1)return k;return 0};
  const stages=[];
  // Non-3 primes use groups 1,2,1 with middle count 1, and C=(3t+4)/4.
  const others=o/q0;
  if(others>1){
   const x=crt([[q0,0],[others,Array.from({length:others},(_,i)=>i).find(i=>md(3*i+4-4*target,others)===0)]]);
   stages.push([0,x],[1,crt([[q0,0],[others,1]])],[0,crt([[q0,0],[others,md(-2-x,others)]])]);
  }
  if(q0>1){
   let f=0;while(pow(2,f,q0)!==q0-1)f++;
   const x=crt([[q0,md(-2*target,q0)],[others,0]]); stages.push([0,x],[f,x]);
  }
  stages.forEach(([e,k])=>append(V,e,k));
  dyad(V,target);
  const [a,c]=read(V);assert(md(a,o)===0&&c===target,'neutral packet');
  return V;
 }
 return {m,d,o,r,bits,append,read,seed,correct,value};
}
for(let m=1;m<=81;m++) {
 const f=solver(m);
 for(let y=1;y<2*m;y+=2)if(m%3||y%3){
  const {U,V,sign}=f.seed(y);
  if(y<8)for(let z of [0,1,5,31,47]){
   const bits=f.bits(z*f.o), P=f.correct(z*f.o,bits);
   const e=(U.at(-1)??0)+f.r+2, w=(P.at(-1)??0)+f.r+2;
   // Shifting a packet changes A by a power of two but leaves C unchanged.
   const W=U.concat(P.map(i=>i+e),bits.map(i=>i+e+w));
   assert(f.value(W,V,sign)===md(y,m),'growth changed residue');
  }
 }
}
console.log('All compatible residues at moduli through 81: direct tag programming, including residue-neutral continuations.');

function physical(A,B,s){
 let V=Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>i<5&&j<5?+([1,2].includes(md(j-i,5))):0));
 const w=s?20:24;for(let i=0;i<5;i++){V[5][i]=w>>i&1;V[i][5]=1-V[5][i];}
 function extend(x,right){for(;x;x=Math.floor(x/2)){
   const dig=x%2, n=V.length, row=[];
   for(let i=0;i<n;i++){const a=(i===5&&dig)?!right:right;V[i].push(+a);row.push(+!a);}
   V.push(row.concat(0));
 }}
 extend(A,true);extend(B,false);
 const n=V.length,F=(1<<n)-1,D=new Float64Array((1<<n)*n);
 for(let m=1;m<=F;m++)for(let i=0;i<n;i++)if(m>>i&1){
 const u=m^(1<<i);if(!u){D[m*n+i]=1;continue;}
 for(let j=0;j<n;j++)if(V[j][i])D[m*n+i]+=D[u*n+j];
 }
 return D.slice(F*n).reduce((a,b)=>a+b,0);
}
function C(x){if(!x)return 0;const y=Math.floor(x/2);return C(y)+(x%2)*(y+y%2);}
for(let a=0;a<=9;a++)for(let b=0;b<=9;b++)for(let s=0;s<2;s++){
 const value=41+2*s+57*a+78*b+120*a*b-15*(C(a)+C(b))-9*(a%2)-6*(b%2);
 assert(physical(a,b,s)===value,'literal tournament count');
}
console.log('200 independent physical tournament counts pass.');

