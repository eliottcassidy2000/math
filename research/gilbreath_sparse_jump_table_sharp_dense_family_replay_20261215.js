// node; BigInt replay, including a 193-rail instance with 48 folds.
const mod=(x,m)=>(x%m+m)%m;
const ceil2=m=>Math.ceil(Math.log2(m));
function run(M,t,largeTerminal=false){
 const m=BigInt(M),s=ceil2(M),A=Array(t);
 for(let i=t-1;i>=0;i--){
  let floor=i===t-1?2n*m:4n*A[i+1]+4n*m;
  let r=(i>=1&&i<=s)?mod((1n<<BigInt(i-1))*((m+1n)/2n),m):0n;
  A[i]=floor+mod(r-floor,m);
 }
 if(largeTerminal){const s=A.slice(0,-1).reduce((x,y)=>x+y,0n);A[t-1]=8n*A[0]+mod(-s-8n*A[0],m);}
 const sum=A.reduce((x,y)=>x+y,0n);
 let R=new Set([0]), D=new Map([[m,1n],[(sum/m+1n)*m,-1n]]), J=2;
 const counts=[];
 for(let i=0;i<t-1;i++){
  const by=Array.from({length:M},()=>[]);
  for(const [x,f] of D)by[Number(x%m)].push([x,f]);
  for(const l of by){l.sort((a,b)=>a[0]<b[0]?-1:1);for(let j=1;j<l.length;j++)l[j][1]+=l[j-1][1];}
  function f(x){if(x<=0n)return 0n;const l=by[Number(x%m)];
    let u=0,v=l.length;while(u<v){let j=(u+v)>>1;if(l[j][0]<=x)u=j+1;else v=j;}return u?l[u-1][1]:0n;}
  const a=A[i], E=new Map();
  function add(x,f){let g=(E.get(x)||0n)+f;if(g)E.set(x,g);else E.delete(x);}
  for(let y=1n;y<=m;y++)add(y,f(a+y)+f(a-y));
  for(const [x,f] of D){
   if(x>=a+m+1n)add(x-a,f);
   if(x<=a-1n)add(a+m-x,-f);
  }
  R=new Set([...R].flatMap(r=>[Number(mod(BigInt(r)-a,m)),Number(mod(a-BigInt(r),m))]));
  J+=R.size; D=E;
  if(D.size!==J)throw Error(JSON.stringify({M,t,i,g:D.size,J}));
  if(i>=s&&R.size!==M)throw Error("not saturated");
  counts.push(D.size);
 }
 return {M,t,max:counts.at(-1),bits:sum.toString(2).length};
}
let checks=0;
for(let m=3;m<=41;m+=2)for(let t=ceil2(m)+2;t<=ceil2(m)+9;t++){run(m,t);checks++;}
console.log({checks,large:run(193,48),largeTerminal:run(193,48,true)});
