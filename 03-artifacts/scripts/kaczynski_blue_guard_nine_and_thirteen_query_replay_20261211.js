// Cubic representatives and cycle bases: Hardy/Shannon, cited in companion note.
const cores=[{"E":[[0,1],[5,7],[0,5],[1,2],[6,8],[1,6],[2,3],[7,9],[2,7],[3,4],[8,5],[3,8],[4,0],[9,6],[4,9]],"B":[271,1077,2168,4681,8359,17103]},{"E":[[0,2],[3,1],[0,4],[4,5],[5,1],[4,5],[2,7],[7,3],[6,7],[8,3],[0,9],[9,6],[8,9],[6,10],[10,1],[2,11],[11,8],[10,11]],"B":[40,223,3393,5662,24925,98847,172352]},{"E":[[0,2],[3,1],[2,3],[5,1],[4,5],[0,6],[6,1],[6,7],[0,8],[8,4],[7,9],[9,3],[8,9],[4,10],[10,5],[2,11],[11,7],[10,11]],"B":[103,799,3237,5536,24592,98465,172062]},{"E":[[0,2],[3,1],[2,3],[0,4],[5,1],[0,6],[6,1],[6,7],[4,8],[8,5],[2,9],[9,7],[8,9],[4,10],[10,5],[7,11],[11,3],[10,11]],"B":[103,799,3233,5385,24607,98469,172200]},{"E":[[0,1],[0,2],[3,1],[0,4],[5,1],[6,3],[4,7],[7,5],[6,7],[2,8],[8,3],[9,5],[8,9],[2,10],[10,6],[4,11],[11,9],[10,11]],"B":[217,365,1543,6675,24615,100377,172042]},{"E":[[0,1],[0,2],[3,1],[0,4],[5,1],[6,3],[4,7],[7,5],[6,7],[2,8],[8,3],[4,9],[8,9],[2,10],[10,6],[9,11],[11,5],[10,11]],"B":[217,365,1543,6666,24615,100377,174090]},{"E":[[1,1],[3,0],[0,5],[5,2],[2,6],[0,7],[7,4],[6,7],[2,8],[8,3],[4,9],[9,1],[8,9],[4,10],[10,5],[6,11],[11,3],[10,11]],"B":[1,188,782,5484,24676,98334,172156]}];
function test(cores,budget){let out={};let pc=x=>{let c=0;for(;x;x&=x-1)c++;return c};
for(let z=0;z<cores.length;z++){
 let {E,B}=cores[z], N=1<<B.length,n=1+Math.max(...E.flat()),loop=0,I=[],pm=[];
 for(let i=0;i<E.length;i++){let [a,b]=E[i];if(a===b)loop++;else{for(let j of I)if(E[j].includes(a)&&E[j].includes(b))pm.push((1<<i)|(1<<j));I.push(i)}}
 let base=3*n+6*loop, zdata=[];
 for(let a=0;a<N;a++){let w=0,v=0;for(let i=0;i<B.length;i++)if(a>>i&1)w^=B[i];for(let i=0;i<E.length;i++)if(w>>i&1)v|=1<<E[i][0]|1<<E[i][1];let p=v&-v,j=0;while(p!==j){j=p;for(let i=0;i<E.length;i++)if(w>>i&1){let x=1<<E[i][0]|1<<E[i][1];if(x&p)p|=x}}let bad=p!==v,miss=0;for(let i of I)if(!(w>>i&1)&&(v>>E[i][0]&1)&&(v>>E[i][1]&1))miss|=1<<i;zdata.push({bad,miss})}
 for(let f=1;f<N;f++)for(let g=z===0?0:f+1;g<(z===0?1:N);g++){
  if(z>0&&(f^g)<=g)continue;let W=[];for(let w=1;w<N;w++)if(!(pc(w&f)%2)&&!(pc(w&g)%2))W.push(w);
  if(W.some(w=>zdata[w].bad))continue;
  const evaluations=[...new Set(Array.from({length:N},(_,c)=>W.reduce((a,w,i)=>a|((pc(w&c)%2)<<i),0)))].filter(Boolean);
  for(let k=0;k<=(budget-base)/4;k++){
  let r=out[base+4*k]??={};function stretch(i,l,b){
   if(l===0){if(pm.some(m=>!(m&b)))return;let P=W.flatMap((w,j)=>!(zdata[w].miss&~b)?[j]:[]);if(P.length<9)return;
   function reads(i,k,X){
    if(!k){let h=0;for(const c of evaluations){let w=pc(c & X);if(w<3)return;h+=w===3}
      let key=z+':'+h, a=r[key]??={count:0,witness:{z,h,f,g,b,reads:W.filter((_,i)=>X>>i&1)}};a.count++;
      return;}
    for(let j=i;j<=P.length-k;j++)reads(j+1,k-1,X|1<<P[j]);}
   reads(0,9,0);return;}
   for(let j=i;j<=I.length-l;j++)stretch(j+1,l-1,b|1<<I[j]);}
  stretch(0,k,0)}
 }
}
return out;}
function thirteen(cores,budget){let out={};let pc=x=>{let c=0;for(;x;x&=x-1)c++;return c};
for(let z=0;z<cores.length;z++){
 let {E,B}=cores[z], N=1<<B.length,n=1+Math.max(...E.flat()),loop=0,I=[],pm=[];
 for(let i=0;i<E.length;i++){let [a,b]=E[i];if(a===b)loop++;else{for(let j of I)if(E[j].includes(a)&&E[j].includes(b))pm.push((1<<i)|(1<<j));I.push(i)}}
 let base=3*n+6*loop, zdata=[];
 for(let a=0;a<N;a++){let w=0,v=0;for(let i=0;i<B.length;i++)if(a>>i&1)w^=B[i];for(let i=0;i<E.length;i++)if(w>>i&1)v|=1<<E[i][0]|1<<E[i][1];let p=v&-v,j=0;while(p!==j){j=p;for(let i=0;i<E.length;i++)if(w>>i&1){let x=1<<E[i][0]|1<<E[i][1];if(x&p)p|=x}}let bad=p!==v,miss=0;for(let i of I)if(!(w>>i&1)&&(v>>E[i][0]&1)&&(v>>E[i][1]&1))miss|=1<<i;zdata.push({bad,miss})}
 for(let f=1;f<N;f++)for(let g=z===0?0:f+1;g<(z===0?1:N);g++){
  if(z>0&&(f^g)<=g)continue;let W=[];for(let w=1;w<N;w++)if(!(pc(w&f)%2)&&!(pc(w&g)%2))W.push(w);
  if(W.some(w=>zdata[w].bad))continue;
  const evaluations=[...new Set(Array.from({length:N},(_,c)=>W.reduce((a,w,i)=>a|((pc(w&c)%2)<<i),0)))].filter(Boolean);
  for(let k=0;k<=(budget-base)/4;k++){
  let r=out[base+4*k]??={};function stretch(i,l,b){
   if(l===0){if(pm.some(m=>!(m&b)))return;let P=W.flatMap((w,j)=>!(zdata[w].miss&~b)?[j]:[]);if(P.length<13)return;
   function reads(i,k,X){
    if(!k){let h=0;for(const c of evaluations){let w=pc(c & X);if(w<5)return;h+=w===5}
      let key=z+':'+h, a=r[key]??={count:0,witness:{z,h,f,g,b,reads:W.filter((_,i)=>X>>i&1)}};a.count++;
      return;}
    for(let j=i;j<=P.length-k;j++)reads(j+1,k-1,X|1<<P[j]);}
   reads(0,13,0);return;}
   for(let j=i;j<=I.length-l;j++)stretch(j+1,l-1,b|1<<I[j]);}
  stretch(0,k,0)}
 }
}
return out;}
const a=test(cores,62), b=thirteen(cores,64);
const report=o=>Object.fromEntries(Object.entries(o).filter(([,r])=>Object.keys(r).length).map(([k,r])=>[k,Object.fromEntries(Object.entries(r).map(([h,v])=>[h,v.count]))]));
console.log(JSON.stringify([report(a),report(b)]));
for(const [size,all,best] of [[52,76,7],[54,280,7],[56,2050,6],[58,5220,6],[60,32926,4],[62,65152,4]]){
 const R=Object.entries(a[size]);if(R.reduce((p,[,q])=>p+q.count,0)!==all||Math.min(...R.map(([h])=>+h.split(':')[1]))!==best) throw Error("nine-query mismatch "+size);
}
if(JSON.stringify(report(b))!=='{"64":{"3:7":4}}') throw Error("thirteen-query mismatch");
