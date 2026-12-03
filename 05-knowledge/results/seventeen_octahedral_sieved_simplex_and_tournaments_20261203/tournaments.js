function classes17(){
 function strong(a){const n=a.length,all=(1<<n)-1;for(let rev=0;rev<2;rev++){let mask=1;while(true){let next=mask;for(let i=0;i<n;i++)if(mask>>i&1)next|=rev?(all^a[i]^(1<<i)):a[i];if(next===mask)break;mask=next;}if(mask!==all)return false;}return true;}
 function canonical(a){
  const n=a.length,all=(1<<n)-1, p=[];let count=0,best=null,bestPaths=[];
  const memo=new Int16Array(n*(1<<n)).fill(-1);
  function ways(v,S){if(S===0)return 1;let k=v*(1<<n)+S;if(memo[k]>=0)return memo[k];let adj=a[v]&S,out=0;while(adj&&out<=17){let b=adj&-adj;adj^=b;out+=ways(31-Math.clz32(b),S^b);}return memo[k]=Math.min(18,out);}
  for(let i=0;i<n;i++)count+=ways(i,all^(1<<i));if(count>17)return;
  function visit(v,S){p.push(v);if(!S){let z=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)z.push(String(a[p[i]]>>p[j]&1));let w=z.join("");if(best===null||w<best){best=w;bestPaths=p.slice();}}else {let adj=a[v]&S;while(adj){let b=adj&-adj;adj^=b;visit(31-Math.clz32(b),S^b);}}p.pop();}
  for(let i=0;i<n;i++)visit(i,all^(1<<i));return {best,count,rows:bestPaths.map(i=>bestPaths.reduce((t,j,k)=>t|((a[i]>>j&1)<<k),0))};
 }
 function packs(a){const n=a.length,cycles=[];function step(v,s,m,l){if(l>=3&&l%2===1&&(a[v]>>s&1))cycles.push(m);for(let w=s+1;w<n;w++)if(!(m>>w&1)&&(a[v]>>w&1))step(w,s,m|1<<w,l+1);}for(let v=0;v<n;v++)step(v,v,1<<v,1);let pack=[1];function add(i,m,d){if(d)pack[d]=(pack[d]||0)+1;for(let j=i;j<cycles.length;j++)if(!(m&cycles[j]))add(j+1,m|cycles[j],d+1);}add(0,0,0);return {tri:cycles.filter(x=>x.toString(2).replaceAll("0","").length===3).length,p5:cycles.filter(x=>x.toString(2).replaceAll("0","").length===5).length,pack};}
 let L=[{rows:[2,4,1],count:3}];const summary=[],witness=[];
 while(L.length){
  const n=L[0].rows.length;summary.push([n,L.map(x=>x.count).sort((a,b)=>a-b)]);for(let x of L)if(x.count===17)witness.push({n,rows:x.rows,...packs(x.rows)});
  const next=new Map();for(const t of L)for(let m=1;m<(1<<n)-1;m++){
   const a=t.rows.map((v,i)=>v|((m>>i&1)?0:1<<n)).concat(m);
   if(strong(a)){const r=canonical(a);if(r&&!next.has(r.best))next.set(r.best,r);}
  }
  L=[...next.values()];
 }
 return {summary,witness};
}
const assert=require("node:assert/strict");
const result=classes17();
assert.deepEqual(result.summary,[[3,[3]],[4,[5]],[5,[9,9,11,13,15,15]],[6,[15,15,17,17]]]);
function literal(a) {
 const P=[],R=[];let auto=0;
 function visit(x,s) {
  if(x.length===a.length) {
   if(x.every((v,i)=>i===0||(a[x[i-1]]>>v&1)))P.push(x);
   if(x.every((v,i)=>x.every((w,j)=>i===j||(a[i]>>j&1)!==(a[v]>>w&1))))R.push(x);
   if(x.every((v,i)=>x.every((w,j)=>(a[i]>>j&1)===(a[v]>>w&1))))auto++;
   return;
  }
  for(let v=0;v<a.length;v++)if(!(s>>v&1))visit(x.concat(v),s|1<<v);
 }
 visit([],0);return {P,R,auto};
}
function stats(o) {
 const a=o.rows,{P,R,auto}=literal(a);
 assert.equal(P.length,17);assert.equal(auto,1);assert.equal(R.length,1);
 let partners=0;
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
  const b=a.slice();b[i]^=1<<j;b[j]^=1<<i;
  if(literal(b).P.length===5)partners++;
 }
 const fixed=P.filter(p=>p.every((v,i)=>R[0][v]===p[5-i])).length;
 assert.equal(fixed,5);
 return {...o,reflection:R[0],fixed,partners};
}
const data=result.witness.map(stats);
assert.deepEqual(data.map(c=>[c.pack,c.partners]),[[[1,6,1],2],[[1,8],0]]);
const a=[8,1,3,6,15,31], b=[8,1,35,6,15,27], pa=literal(a),pb=literal(b);
const old=new Set(pa.P.map(String));
assert.equal(pa.P.length,5);assert.equal(pb.P.length,17);
assert(pa.P.every(p=>pb.P.some(q=>String(p)===String(q))));
const newKinds={fixed:0,oldPartner:0,newPartner:0};
for(const p of pb.P)if(!old.has(String(p))){
 const q=p.slice().reverse().map(v=>pb.R[0][v]);
 const type=String(q)===String(p)?"fixed":old.has(String(q))?"oldPartner":"newPartner";
 newKinds[type]++;
}
assert.deepEqual(Object.values(newKinds),[4,4,4]);
console.log(JSON.stringify({summary:result.summary,data,newKinds},null,2));