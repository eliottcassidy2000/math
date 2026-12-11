const assert=require('node:assert/strict');
function cap(d,s,g=0){
 const P=Array.from({length:d+1},(_,i)=>2**(d-i)),q=[],seen=new Set();
 function add(p,b,m,depth){let key=p.join()+"/"+b.join()+"/"+m;if(!seen.has(key)){seen.add(key);q.push([p,b,m,depth]);}}
 add(Array(s).fill(0),Array(s).fill(0),0,0);
 let trans=0;
 for(let t=0;t<q.length;t++){const [p,b,m,k]=q[t];if(p.every(x=>x===d)&&m===(1<<(s-1))-1&&b.every(v=>v%3**g===0))return {d,s,states:q.length,yes:k,trans};
  const x=[],nb=[];
  function dfs(i,delta,mask){if(i===s){add(x.slice(),nb.slice(),mask,k+1);trans++;return;}
   let lo=i&&!(m>>(i-1)&1)? x[i-1]-p[i-1]:0;
   for(let j=lo;j<=d-p[i];j++){
    const c=b[i]+P[p[i]]-P[p[i]+j],v=i?c-delta:0;
    if(v%3)continue;x[i]=p[i]+j;nb[i]=v*2/3;
    dfs(i+1,i?delta:c,mask|(i&&j!==x[i-1]-p[i-1]?1<<(i-1):0));
   }
  }dfs(0,0,m);
 }
 return {d,s,states:q.length,yes:false,trans};
}
const expected=[{"d":4,"g":0,"cap":2,"ret":[[3,17],[false,36]]},{"d":4,"g":1,"cap":1,"ret":[[false,17]]},{"d":4,"g":2,"cap":1,"ret":[[false,17]]},{"d":5,"g":0,"cap":2,"ret":[[3,37],[false,105]]},{"d":5,"g":1,"cap":2,"ret":[[3,37],[false,105]]},{"d":5,"g":2,"cap":1,"ret":[[false,37]]},{"d":6,"g":0,"cap":4,"ret":[[2,77],[4,419],[6,1429],[false,3581]]},{"d":6,"g":1,"cap":3,"ret":[[3,92],[5,457],[false,1429]]},{"d":6,"g":2,"cap":2,"ret":[[5,97],[false,458]]},{"d":7,"g":0,"cap":5,"ret":[[2,151],[3,1035],[4,7398],[5,31866],[false,100381]]},{"d":7,"g":1,"cap":4,"ret":[[3,214],[4,1859],[7,10154],[false,34948]]},{"d":7,"g":2,"cap":2,"ret":[[3,216],[false,2195]]}];
for(const {d,g,cap:max,ret} of expected){const actual=[];for(let s=2;s<=max+1;s++){const r=cap(d,s,g);actual.push([r.yes,r.states]);}assert.deepEqual(actual,ret);console.log(d,g,max,actual);}
