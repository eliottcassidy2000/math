
function calc(n,T){
 const w=n-1, id=(a,b)=>a*n+b;
 const rows=new Int32Array(n);
 let t=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const b=(T>>t++)&1;rows[b?i:j]|=1<<(b?j:i);}
 const coeff=new Int32Array(n+1), R=new Int32Array(n+1);
 function check(last,used,m,d){
  if(used===(1<<w)-1){
   if(rows[last]>>w&1)m++;
   // m optional legal gaps, d mandatory legal gaps
   let c=1;
   for(let q=0;q<=m;q++){R[q+d]+=c;c=c*(m-q)/(q+1);}
   return;
  }
  for(let v=0;v<w;v++)if(!(used>>v&1)){
   if(last<0)check(v,used|1<<v,(rows[w]>>v)&1,0);
   else{
    const ok=(rows[last]>>w&1)&&(rows[w]>>v&1);
    if(rows[last]>>v&1)check(v,used|1<<v,m+!!ok,d);
    else if(ok)check(v,used|1<<v,m,d+1);
   }
  }
 }
 check(-1,0,0,0);
 for(let r=1;r<=n;r++){let c=1;for(let j=0;j<=r;j++){if(j)coeff[j]+=((r-j)&1?-1:1)*c*R[r];c=c*(r-j)/(j+1);}}
 return Array.from(coeff).slice(1);
}
function effect(n,mask){let e=0,t=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(((mask>>i^mask>>j)&1))e|=1<<t++;else t++;return e;}

function hp(rows){const n=rows.length,F=(1<<n)-1,d=new Uint32Array((F+1)*n);
 for(let x=0;x<n;x++)d[(1<<x)*n+x]=1;
 for(let S=1;S<=F;S++)for(let x=0;x<n;x++)if(d[S*n+x]){
  let U=rows[x]&~S;
  while(U){let m=U&-U,y=31-Math.clz32(m);U^=m;d[(S|m)*n+y]+=d[S*n+x];}
 }
 return d.slice(F*n).reduce((a,b)=>a+b,0);
}
const rows=Array.from({length:7},(_,i)=>[1,2,4].reduce((s,r)=>s|1<<((i+r)%7),0));
function sw(rows,mask){return rows.map((r,i)=>{const F=(1<<rows.length)-1;return r^((mask>>i&1)?F^mask:mask);});}
const all=Array.from({length:64},(_,i)=>hp(sw(rows,i)));
const counts={};for(const x of all)counts[x]=(counts[x]??0)+1;
console.log({paley:hp(rows),counts,witnesses:[0,1,2,3].map(x=>all[x]),sum:all.reduce((a,b)=>a+b,0)});

const cases=[
 {base:220336728,x:32,y:66,cut:98,expect:[[-17,112,0,0,0,0,0,0],[-15,112,0,0,0,0,0,0]]},
 {base:220370529,x:85,y:105,cut:60,expect:[[-27,30,118,18,0,0,0,0],[-25,30,118,18,0,0,0,0]]}
];
for(const {base,x,y,cut,expect} of cases){
 if((x^y)!==cut)throw Error("cut");
 const masks=[x,y].map(k=>base^effect(8,k)),coefs=masks.map(m=>calc(8,m));
 if(JSON.stringify(coefs)!==JSON.stringify(expect))throw Error("coefficients");
 const grow=(k,T)=>{
 const n=k+7,A=Array(n).fill(0);let l=0;
 for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){
  const b=T>>l++&1,u=b?i:j,v=b?j:i;
  if(u===7)for(let p=7;p<n;p++)A[p]|=1<<v;
  else if(v===7)for(let p=7;p<n;p++)A[u]|=1<<p;
  else A[u]|=1<<v;
 }
 for(let i=7;i<n;i++)for(let j=i+1;j<n;j++)A[i]|=1<<j;
 return A;
 };
 for(let k=1;k<=4;k++)for(let i=0;i<2;i++){
  const literal=hp(grow(k,masks[i]));
  if(literal!==coefs[i].reduce((a,b,j)=>a+b*(j+1)**k,0))throw Error("literal");
 }
 console.log({cut,coefs,witnessesAtOne:masks.map(m=>hp(grow(1,m)))});
}
const floor=10n**3227n;
const A=k=>112n*2n**BigInt(k)-17n;
if(A(10713)>floor||A(10715)<=floor||(A(10715)+1n)%3n!==1n)throw Error("threshold");
