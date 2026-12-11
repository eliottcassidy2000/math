
const FER=[5,17,257,65537];
const gcd=(x,y)=>y?gcd(y,x%y):x;
const prime=p=>{if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;};
function audit(abs,ex){
 const items=[...abs,...ex],pr=abs.map(z=>z[0]),n=pr.length;
 const maskOf=[];
 for(let m=0;m<16;m++){let j=0;while(j<4&&(m&(1<<j)))j++;let plus=[0];for(let i=0;i<4;i++)if(m&(1<<i))plus.push(...plus.map(g=>g+(2<<i)));maskOf.push([j,plus]);}
 const cap=Array(n).fill(1);let top=0;
 for(let [p,g,row] of items){
  if(!prime(p)||p-1!==(2**g)*row.reduce((a,v,i)=>a*pr[i]**v,1))throw Error("item "+p);
  top+=g;for(let i=0;i<n;i++)cap[i]+=row[i];
 }
 const sel=[];
 for(let f=0;f<1<<items.length;f++){
  const d=Array(n).fill(0);let g=0;
  for(let i=0;i<items.length;i++)if(f>>i&1){g+=items[i][1];for(let k=0;k<n;k++)d[k]+=items[i][2][k];}
  sel.push([f,g,d]);
 }
 const best=Array.from({length:5},()=>[1,1]);
 const a=Array(n).fill(0);
 function go(i){
  if(i<n){for(a[i]=0;a[i]<=cap[i];a[i]++)go(i+1);return;}
  const poly=new Uint16Array(top+1);
  outer:for(let [f,g,d] of sel){
    for(let j=0;j<n;j++)if(d[j]>a[j]||(d[j]<a[j]&&!(f>>j&1)))continue outer;
    poly[g]++;
  }
  for(let [j,sh] of maskOf){
   let C=new Uint16Array(top+32);
   for(let g=0;g<=top;g++)if(poly[g])for(let t of sh)C[g+t]+=poly[g];
   let L=0,prev=0;
   for(let g=0;g<C.length;g++){L+=C[g];let z=L+C[g];if(z*best[j][1]<prev*best[j][0])best[j]=[z,prev];prev=Math.max(prev,z);}
  }
 }
 go(0);
 return best.map(([a,b])=>{let d=gcd(a,b);return [a/d,b/d];});
}

const A=[[3,1,[0,0,0,0,0,0]],[7,1,[1,0,0,0,0,0]],
 [43,1,[1,1,0,0,0,0]],[1033,3,[1,0,1,0,0,0]],
 [13,2,[1,0,0,0,0,0]],[19,1,[2,0,0,0,0,0]]];
const P=[[79,1,[1,0,0,0,1,0]],[6199,1,[1,0,0,1,0,0]],
 [4903,1,[1,0,1,0,0,1]]];
const S=[[2,3],[4,5],[8,9],[16,17],[32,33]];
const assert=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify(a));};

const old=[...P,[457,3,[1,0,0,0,0,1]]];
const p127=[127,1,[2,1,0,0,0,0]];
const axs=[[79,1,[1,0,0,0,1,0]],[157,2,[1,0,0,0,1,0]]];
const bxs=[[6199,1,[1,0,0,1,0,0]],[24793,3,[1,0,0,1,0,0]]];
assert(audit(A,old),S);
for(const a of axs) for(const b of bxs)assert(audit(A,[a,b,p127]),S);
const early=[[3,1,[0,0,0]],[7,1,[1,0,0]],[43,1,[1,1,0]]];
assert(audit(early,[[13,2,[1,0,0]],[19,1,[2,0,0]],[37,2,[2,0,0]]]),S);
console.log("All six exact bank certificates pass.");
const extended=[...[37,73,127,1009,1033,1549,5419,10837,21673].map(p=>[13,19,p]),...[73,1009,1033,5419,10837,21673].map(p=>[13,127,p])];
function row(p){let t=p-1,g=0;while(!(t%2)){t/=2;g++;}const r=[3,7,43].map(q=>{let c=0;while(!(t%q)){t/=q;c++;}return c;});if(t!==1)throw Error(p);return [p,g,r];}
for(const bank of extended)assert(audit(early,bank.map(row)),S);
const banks=[...extended,[79,6199,4903,457],...[79,157].flatMap(a=>[6199,24793].map(b=>[a,b,127]))];
const core2=[[3,1,[0,0]],[13,2,[1,0]]];
const terms2=[[7,1,[1,0]],[19,1,[2,0]]];
assert(audit(core2,terms2),S);
banks.push([7,19],[7,53]);assert(audit(core2,[[7,1,[1,0]],[53,2,[0,1]]]),S);
const a13=[[3,1,[0,0,0]],[7,1,[1,0,0]],[13,2,[1,0,0]]];
const a19=[[3,1,[0,0,0]],[7,1,[1,0,0]],[19,1,[2,0,0]]];
assert(audit(a13,[[19,1,[2,0,0]],[43,1,[1,1,0]],[1093,2,[1,1,1]]]),S);
assert(audit(a19,[[13,2,[1,0,0]],[29,2,[0,1,0]],[43,1,[1,1,0]]]),S);
banks.push([19,43,1093],[13,29,43]);

const tri=[[3,1,[0,0,0]],[7,1,[1,0,0]],[13,2,[1,0,0]]];
const triT=[[43,1,[1,1,0]],[73,3,[2,0,0]],[6553,3,[2,1,1]]];
const tiny=[[3,1,[0]]];
const mid=[[3,1,[0,0,0,0]],[7,1,[1,0,0,0]],[43,1,[1,1,0,0]],[13,2,[1,0,0,0]]];
const midT=[[1033,3,[1,0,1,0]],[19,1,[2,0,0,0]],[1093,2,[1,1,0,1]]];
const stage=[
 [tiny,[[13,2,[1]]]],
 [tiny,[[7,1,[1]]]],
 [tri,triT],
 [mid,midT],
 [A,old],
 [A,[axs[1],bxs[1],p127]]
];
const previous=new Set();
for(const [index,[abs,term]] of stage.entries()){
 if(index>0)assert(audit(abs,term),S);
 else for(let j=0;j<=4;j++){
   const a=new Uint16Array(40);
   for(let h=0;h<(1<<j);h++)for(let g=1;g<=3;g++)a[2*h+g]++;
   let sum=0,hi=0;
   for(const k of a){sum+=k;const z=sum+k;if(z*S[j][1]<hi*S[j][0])throw Error("one-stage residual");hi=Math.max(z,hi);}
 }
 for(const [p] of term)if(previous.has(p)||(p-1)%3)throw Error("invalid frozen-prime ladder");
 for(const [p] of [...abs,...term])previous.add(p);
}
banks.push(triT.map(x=>x[0]),midT.map(x=>x[0]));
function bg(x,y){return y?bg(y,x%y):x;}
function lcm(x,y){return x/bg(x,y)*y;}
function charge(p){let o=p-1;while(o%2===0)o/=2;return BigInt(p*o);}
let U=[2187n];
for(const bank of banks){
 const options=[...new Set(U.flatMap(u=>bank.map(p=>lcm(u,charge(p)))))].sort((a,b)=>a<b?-1:a>b?1:0);
 U=[];
 for(const d of options)if(!U.some(e=>d%e===0n))U.push(d);
}

function promoted(abs,term){
 const whole=[...abs,...term], n=whole.length;
 const mat=whole.map(([p,g,r])=>[p,g,[...r,...Array(n-r.length).fill(0)]]);
 const cap=Array(n).fill(1), stride=Array(n), primes=mat.map(x=>BigInt(x[0]));
 let N=1,G=0;
 for(const [p,g,r] of mat){G+=g;for(let j=0;j<n;j++)cap[j]+=r[j];}
 for(let j=0;j<n;j++){stride[j]=N;N*=cap[j]+1;}
 const a=Array.from({length:G+1},()=>new Int32Array(N));
 for(let f=0;f<1<<n;f++){
   const r=Array(n).fill(0);let g=0;
   for(let j=0;j<n;j++)if(f>>j&1){g+=mat[j][1];for(let p=0;p<n;p++)r[p]+=mat[j][2][p];}
   let i=r.reduce((s,v,j)=>s+v*stride[j],0);
   const out=a[g];
   function push(j,i,sg){if(j===n){out[i]+=sg;return;}push(j+1,i,sg);if(!(f>>j&1))push(j+1,i+stride[j],-sg);}
   push(0,i,1);
 }
 for(const v of a)for(let j=0;j<n;j++){const s=stride[j],b=s*(cap[j]+1);for(let p=0;p<N;p+=b)for(let i=p+s;i<p+b;i++)v[i]+=v[i-s];}
 const Masks=[];for(let m=0;m<16;m++){let j=0;while(j<4&&(m>>j&1))j++;let plus=[0];for(let h=0;h<4;h++)if(m>>h&1)plus.push(...plus.map(g=>g+(2<<h)));Masks.push([j,plus]);}
 const den=[3,5,9,17,33],num=[2,4,8,16,32],gen=[];
 const powers=cap.map((v,j)=>Array.from({length:v+1},(_,k)=>primes[j]**BigInt(k)));
 const v=new Int32Array(G+32);
 for(let i=0;i<N;i++){
   const x=powers.reduce((b,p,j)=>b*p[Math.floor(i/stride[j])%(cap[j]+1)],1n);
   if(gen.some(p=>x%p===0n))continue;
   for(const [j,M] of Masks){
     v.fill(0);for(let h=0;h<=G;h++)if(a[h][i])for(const t of M)v[h+t]+=a[h][i];
     let sum=0,hi=0,bad=false;
     for(let g=0;g<v.length;g++){sum+=v[g];const z=sum+v[g];if(z*den[j]<hi*num[j]){bad=true;break;}if(z>hi)hi=z;}
     if(bad){gen.push(x);break;}
   }
 }
 return [N,gen];
}
function minimal(A){const Z=[...new Set(A)].sort((a,b)=>a<b?-1:a>b?1:0);const L=[];for(const x of Z)if(!L.some(d=>x%d===0n))L.push(x);return L;}
const promotedCharts=[
  ...extended.map(b=>[early,b.map(row)]),[A,old],...axs.flatMap(a=>bxs.map(b=>[A,[a,b,p127]])),
  [core2,terms2],[core2,[[7,1,[1,0]],[53,2,[0,1]]]],
  [a13,[[19,1,[2,0,0]],[43,1,[1,1,0]],[1093,2,[1,1,1]]]],
  [a19,[[13,2,[1,0,0]],[29,2,[0,1,0]],[43,1,[1,1,0]]]],
  [tiny,[[13,2,[1]],[19,1,[2]],[37,2,[2]]]], ...stage.slice(0,4)
];
const histories=[];
for(const [abs,t] of promotedCharts){
 const [N,P]=promoted(abs,t);
 const G=minimal(P);
 U=minimal(U.flatMap(x=>G.map(z=>lcm(x,z))));
 histories.push([t.map(r=>r[0]),N,G.length,U.length]);
}
console.log(histories);
const IE=new Map();
for(const d of U){
 const T=new Map(IE);
 const add=(x,k)=>T.set(x,(T.get(x)||0n)+k);
 add(d,1n);
 for(const [x,k] of IE)add(lcm(x,d),-k);
 IE.clear();for(const [x,k] of T)if(k)IE.set(x,k);
}
const dd=U.reduce(lcm,1n);
const nn=[...IE].reduce((s,[x,k])=>s+k*(dd/x),0n);
const g0=bg(nn,dd);
if(U.length!==24||IE.size!==101||nn*10n**16n>=133n*dd)throw Error('exact density');

console.log({banks:banks.length, ladder:stage.map(r=>r[1].map(x=>x[0])),generators:U.map(String),terms:IE.size, numerator:String(nn/g0),denominator:String(dd/g0)});
