// Direct incidence replays for the two smallest even-girth arithmetic budgets.
function check(V, lines, expected){
  const G=Array.from({length:V.length+lines.length},()=>[]);
  lines.forEach((row,i)=>row.forEach(x=>{const j=V.indexOf(x);G[j].push(V.length+i);G[V.length+i].push(j);}));
  let diam=0,girth=Infinity;
  for(let root=0;root<G.length;root++){
    let d=Array(G.length).fill(-1),p=[],q=[root];d[root]=0;
    for(let j=0;j<q.length;j++)for(let w of G[q[j]])if(d[w]<0){
      d[w]=d[q[j]]+1;p[w]=q[j];q.push(w);
    }else if(p[q[j]]!==w&&p[w]!==q[j])girth=Math.min(girth,1+d[w]+d[q[j]]);
    if(q.length!==G.length)throw Error("disconnected");diam=Math.max(diam,...d);
  }
  const n=G.length,m=G.reduce((s,row)=>s+row.length,0)/2,h=m-n+1;
  const got=[n,m,h,m+h,girth,diam];
  if(got.join()!==expected.join())throw Error(got);
  console.log(JSON.stringify(got));
}
const pts=m=>Array.from({length:(1<<m)-1},(_,i)=>i+1);
const isotropic=(x,y)=>((((x&1)*((y>>2)&1))^(((x>>1)&1)*((y>>3)&1))^(((x>>2)&1)*(y&1))^(((x>>3)&1)*((y>>1)&1)))===0);
function lines(V,ok){
  const L=[];
  for(let x of V)for(let y of V)if(x<y&&y<(x^y)&&ok(x,y))L.push([x,y,x^y]);
  return L;
}
check(pts(3),lines(pts(3),()=>true),[14,21,8,29,6,3]);
check(pts(4),lines(pts(4),isotropic),[30,45,16,61,8,4]);
