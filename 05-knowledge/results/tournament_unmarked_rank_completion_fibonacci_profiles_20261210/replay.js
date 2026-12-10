function rank(M){
 const a=M.map(r=>r.slice()),n=a.length;let i=0;
 for(let j=0;j<n;j++){
  let k=i;while(k<n&&!a[k][j])k++;if(k===n)continue;
  [a[i],a[k]]=[a[k],a[i]];
  for(let k=i+1;k<n;k++)if(a[k][j])for(let l=j;l<n;l++)a[k][l]^=a[i][l];
  i++;
 }
 return i;
}
function board(n,u,v){
 let i=0, j=0;
 return Array.from({length:n},(_,a)=>Array.from({length:n},(_,b)=>b===a?1:b>a?(u>>(i++))&1:(v>>(j++))&1));
}
function rook(A){
 const a=A.map(r=>r.slice()),n=a.length,rows=Array.from({length:n},(_,i)=>i),cols=rows.slice(),p=[];
 while(true){
  let i=-1,j=-1;
  for(const h of rows){const C=cols.filter(k=>k>=h&&a[h][k]);if(C.length){i=h;j=C.at(-1);break}}
  if(i<0)break;
  for(const k of cols)if(k<j&&a[i][k])for(let h=0;h<n;h++)a[h][k]^=a[h][j];
  for(const h of rows)if(h>i&&a[h][j])for(let k=0;k<n;k++)a[h][k]^=a[i][k];
  rows.splice(rows.indexOf(i),1);cols.splice(cols.indexOf(j),1);p.push([i,j]);
 }
 return {p,raw:rows.map(i=>cols.filter(j=>j<i).length)};
}
function law(n,{p,raw}){
 let D=[1];
 for(const d of raw){
  let E=Array(D.length+1).fill(0);
  D.forEach((x,i)=>{if(x){E[i]+=x*2**(i-d);E[i+1]+=x*(1-2**(i-d));}});
  D=E;
 }
 const out=[...Array(p.length).fill(0),...D];return out.map(x=>Math.round(x*2**(n*(n-1)/2)));
}
let checks=0;
for(let n=1;n<=5;n++){
 const s=2**(n*(n-1)/2), groups=new Map();
 for(let u=0;u<s;u++){
   let counts=Array(n+1).fill(0);
   for(let v=0;v<s;v++){counts[rank(board(n,u,v))]++;checks++;}
   const {p,raw}=rook(board(n,u,0)),target=law(n,{p,raw});
   if(counts.join()!==target.join())throw [n,u,counts,target];
   const code=[p.length,...raw.map((d,i)=>d-i).sort((a,b)=>a-b)].join();
   if(groups.has(code)&&groups.get(code).join()!==counts.join())throw "loss";
   groups.set(code,counts);
 }
 if(new Set(Array.from(groups.values(),x=>x.join())).size!==groups.size)throw "not complete";
 console.log(n,groups.size);
}
console.log(checks);