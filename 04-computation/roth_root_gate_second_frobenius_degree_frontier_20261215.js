
const md=(x,p)=>((x%p)+p)%p;
function inv(x,p){let r=1,z=p-2;while(z){if(z&1)r=md(r*x,p);x=md(x*x,p);z>>=1;}return r;}
const E=(a,t,p)=>{let w=0;for(const x of [...a].reverse())w=md(w*t+x,p);return w;};
const ps=[...Array(300)].map((_,i)=>i).filter(n=>n>5&&!Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>2+i).some(i=>n%i===0));
let all=0,empty=0,square=0;
for(const p of ps){
 const k=[-36,48,-16], f=[-6,11,-6,1], r3=[-1,-12,4], tag=Array.from({length:p-1},(_,i)=>i+1);
 const target=[0,1,2].map((_,i)=>md(E(k,i+1,p),p));
 if(tag.some(t=>!E(r3,t,p)))square++;else empty++;
 function rem(a){
  let u=a.map(x=>md(x,p));while(u.length>3){const c=u.pop(),j=u.length-3;for(let k=0;k<3;k++)u[j+k]=md(u[j+k]-c*f[k],p);}while(u.length&&!u.at(-1))u.pop();return u;
 }
 function rank(mat,p){
 const rows=mat.map(v=>[...v]);let k=0;
 for(let j=0;j<(rows[0]?.length??0);j++){
  const z=rows.findIndex((a,i)=>i>=k&&md(a[j],p));if(z<0)continue;
  [rows[k],rows[z]]=[rows[z],rows[k]];const r=inv(md(rows[k][j],p),p);
  for(let i=k+1;i<rows.length;i++){const z=md(r*rows[i][j],p);for(let l=j;l<rows[i].length;l++)rows[i][l]=md(rows[i][l]-z*rows[k][l],p);}k++;
 }return k;
}
function valid(q,u){
  if(tag.some(t=>E(q,t,p)===0))return false;
  let z=Array(q.length+2).fill(0);q.forEach((x,i)=>k.forEach((y,j)=>z[i+j]=md(z[i+j]+x*y,p)));
  return rem(z).length-1<=u;
 }
 for(let u=0;u<=2;u++)for(let v=0;v<=2;v++){
  let brute=false;
  for(let m=0;m<=v&&!brute;m++)for(let a=0;a<(p<=61?p**m:1)&&!brute;a++){
   const q=Array.from({length:m},(_,i)=>Math.floor(a/p**i)%p).concat([1]);if(valid(q,u))brute=true;
  }
  const want=u===2||(u===1&&v===2)||(u===0&&v===2&&!tag.some(t=>!E(r3,t,p)));
  if(p<=61&&want!==brute)throw Error(JSON.stringify({p,u,v,want,brute}));
  const basis=Array.from({length:v+1},(_,j)=>rem([...Array(j).fill(0),...k]));
  const mat=Array.from({length:2-u},(_,j)=>basis.map(z=>z[j+u+1]||0));
  const r=rank(mat,p);
  const found=tag.every(t=>rank([...mat,Array.from({length:v+1},(_,j)=>E([...Array(j).fill(0),1],t,p))],p)>r);
  if(found!==want)throw Error(JSON.stringify({p,u,v,found,want}));
  all++;
 }
 let yes=false;for(let c=1;c<p;c++){const q=[-1+c*f[0],-12+c*f[1],4+c*f[2],c];if(valid(q,0)){yes=true;break;}}
 if(!yes)throw Error("no cubic denominator");
 if(inv(2,p)!==(p+1)/2)throw Error("field");
}
console.log(JSON.stringify({primeFixtures:ps.length,caseChecks:all,quadraticHasRoot:square,quadraticUnit:empty}));
