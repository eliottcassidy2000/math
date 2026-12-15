// Exact local terms for the positive-variance proof on math/main.
function coll(g,h,signs){
  let w=Array(g+1).fill(0);w[0]=-1;w[g]=1;
  for(const row of signs){
    if(w.reduce((a,b)=>a+b,0)!==0)return false;
    let sum=0;w=row.map((s,j)=>{sum+=w[j];return -sum*s});
  }
  return Math.abs(w[0])===1&&w[h]===-w[0]&&w.slice(1,h).every(x=>x===0);
}
function run(g,h){
  const widths=Array.from({length:g-h},(_,i)=>g-i),n=widths.reduce((a,b)=>a+b,0);
  let accepted=0; const scores=widths.map(()=>0);
  for(let bits=0;bits<2**n;bits++){
    let j=0;const signs=widths.map(w=>Array.from({length:w},()=>((bits>>j++)&1)?1:-1));
    if(!coll(g,h,signs))continue;
    let near=false;for(let w=h*2;w<g;w*=2)near ||=coll(w,h,signs.slice(g-w));
    if(near)continue;
    accepted++;for(let r=0;r<signs.length;r++)for(let i=0;i<signs[r].length-1;i++)
      scores[r]+=signs[r][i]*signs[r][i+1];
  }
  return [g,h,2**n,accepted,scores];
}
const result=[[2,1],[4,2],[4,1]].map(([g,h])=>run(g,h));
const expected=[[2,1,4,2,[-2]],[4,2,128,16,[-32,0]],[4,1,512,8,[8,-16,8]]];
if(JSON.stringify(result)!==JSON.stringify(expected))throw Error("Walsh table mismatch");
console.log(JSON.stringify(result));
