{

const p=5,allowed=Array.from({length:p},(_,i)=>{const out=[];for(let a=0;a<=12;a++){
 const R=Array(p).fill(0);R[i]=a;
 const dfs=(j,sum,sq)=>{if(j===p){if(!sum&&sq===15*a)out.push(R.slice());return;}
  if(j===i){dfs(j+1,sum,sq);return;}
  for(let x=-7;x<=7;x++){if(sq+x*x>15*a)continue;R[j]=x;dfs(j+1,sum+x,sq+x*x);}
 };
 dfs(0,a,a*a);
 }return out;});
const R=[],hist={},classSet=new Set(),w={};let calls=0;
function* perms(a,k=0){if(k===a.length){yield a;return;}for(let i=k;i<a.length;i++){[a[k],a[i]]=[a[i],a[k]];yield*perms(a,k+1);[a[k],a[i]]=[a[i],a[k]];}}
function go(i,tr){
 calls++;
 if(i===p){let m=tr/15;hist[m]=(hist[m]??0)+1;let z=null;for(const v of perms([0,1,2,3,4])){const k=v.map(i=>v.map(j=>R[i][j]).join(',')).join(';');if(z===null||k<z)z=k;}classSet.add(z);w[z]=m;return;}
 for(const a of allowed[i]){
  if(i&&a[i]<R[i-1][i-1])continue;
  if(tr+a[i]>60)continue;
  let ok=true;for(let j=0;j<i;j++)if(R[j][i]!==a[j]||R[j].reduce((s,x,k)=>s+x*a[k],0)!==15*a[j]){ok=false;break;}
  if(ok){R.push(a);go(i+1,tr+a[i]);R.pop();}
 }
}
go(0,0);console.log({rows:allowed.map(x=>x.length),calls,hist,classes:[...classSet].map(z=>[w[z],z])});

if(classSet.size!==6||calls!==405)throw Error('coarse count');
}
{

const parse=s=>s.split(';').map(r=>r.split(',').map(Number));
const M=[
"0,0,0,0,0;0,0,0,0,0;0,0,0,0,0;0,0,0,0,0;0,0,0,0,0",
"0,0,0,0,0;0,0,0,0,0;0,0,10,-5,-5;0,0,-5,10,-5;0,0,-5,-5,10",
"2,-3,-3,2,2;-3,6,3,-6,0;-3,3,6,0,-6;2,-6,0,8,-4;2,0,-6,-4,8",
"12,-3,-3,-3,-3;-3,12,-3,-3,-3;-3,-3,2,2,2;-3,-3,2,2,2;-3,-3,2,2,2",
"10,-5,-5,0,0;-5,4,1,-3,3;-5,1,4,3,-3;0,-3,3,6,-6;0,3,-3,-6,6",
"12,-3,-3,-3,-3;-3,12,-3,-3,-3;-3,-3,12,-3,-3;-3,-3,-3,12,-3;-3,-3,-3,-3,12"
].map(parse);
const check=[[16,1],[64,4],[64,4],[196,19],[196,19],[1,1]];
for(const [num,A] of M.entries()){
 const Q=A.map((r,i)=>r.map((v,j)=>v+13-(i===j?8:0)));
 const p=5,allowed=Array.from({length:p},(_,i)=>{const out=[];
  for(let a=Math.max(-8,-Q[i][i]);a<=Math.min(7,Q[i][i]);a++){
   if((a+Q[i][i])%4!==0)continue;
   const R=Array(p).fill(0);R[i]=a;
   const dfs=(j,sq)=>{
    if(j===p){if(sq===56-a)out.push(R.slice());return;}
    if(j===i){dfs(j+1,sq);return;}
    for(let x=-Math.min(7,Q[i][j]);x<=Math.min(7,Q[i][j]);x++){
     if((x+Q[i][j])%2||sq+x*x>56-a)continue;R[j]=x;dfs(j+1,sq+x*x);
    }
   };
   dfs(0,a*a);
  }return out;
 });
 const Rs=[],solutions=[];
 function go(i){
  if(i===p){solutions.push(Rs.map(r=>r.slice()));return;}
  for(const a of allowed[i]){
   let ok=true;
   for(let j=0;j<i;j++)if(Rs[j][i]!==a[j]||Rs[j].reduce((s,x,k)=>s+x*a[k],0)!==-a[j]){ok=false;break;}
   if(ok){Rs.push(a);go(i+1);Rs.pop();}
  }
 }
 go(0);
 const group=new Set();
 for(const v of solutions){let best=null;for(let z=0;z<32;z++){const w=v.map((r,i)=>r.map((x,j)=>((z>>i^z>>j)&1)?-x:x)).flat().join(',');if(best===null||w<best)best=w;}group.add(best);}
 if(solutions.length!==check[num][0]||group.size!==check[num][1])throw Error('contrast count');
 console.log({num,diag:Q.map((r,i)=>r[i]),candidates:allowed.map(x=>x.length),count:solutions.length,gauges:group.size,example:solutions[0]});
}

}
