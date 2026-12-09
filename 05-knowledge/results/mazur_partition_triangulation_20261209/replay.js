const ord=["01","02","03","04","05","12","13","14","15","23","24","25","34","35","45"];
const S=k=>ord.filter(e=>e.includes(String(k)));
const cuts=[];
for(let i=1;i<6;i++)for(let j=i+1;j<6;j++){
 const A=new Set(["0",String(i),String(j)]);cuts.push({id:[0,i,j].join(""),xs:ord.filter(e=>A.has(e[0])!==A.has(e[1]))});
}
const pairs=(a,b)=>a.filter(x=>b.includes(x)).length;
const quota=[{e:["02","03","05"],t:["C9","C10","C12"]},{e:["13","14","15"],t:["C2","C3","C4"]},{e:["24","25","35","45"],t:["C5","C6","C7","C8"]},{e:["23","34"],t:["D4","D6"]}];
const perms=a=>a.length?a.flatMap((x,i)=>perms(a.slice(0,i).concat(a.slice(i+1))).map(p=>[x,...p])):[[]];
const fix={"01":"1","04":"D8","12":"D2"};
const odd=["1","C3","C5","C7","C9"],wide=["1","C3","C9","C2","C4","C6","C8","C10","C12"];
let dists={},par={},joint={},best=Infinity,wit=[],n=0, sameE={};
function walk(i,g){
 if(i===quota.length){
  n++;
  const de=ord.filter(x=>odd.includes(g[x])),ge=ord.filter(x=>wide.includes(g[x]));
  const bestS=5-Math.max(...[0,1,2,3,4,5].map(j=>pairs(S(j),de)));
  const bestQ=9-Math.max(...cuts.map(c=>pairs(c.xs,ge)));
  const k=[bestS,bestQ].join();
  joint[k]=(joint[k]??0)+1;
  const deg=[0,1,2,3,4,5].map(j=>pairs(S(j),de));const ds=deg.slice().sort((a,b)=>b-a).join("");
  dists[ds]=(dists[ds]??0)+1;
  if(deg.every(x=>x%2===deg[0]%2))par[ds]=(par[ds]??0)+1;
  for(let j=0;j<6;j++)for(const {id,xs} of cuts)if(id.includes(String(j))){
    const bs=5-pairs(S(j),de),bq=9-pairs(xs,ge),sum=bs+bq;
    if(sum<best){best=sum;wit=[];}if(sum===best)wit.push([bs,bq,j,id,g]);
  }
  return;
 }
 for(const p of perms(quota[i].t)){const h={...g};quota[i].e.forEach((e,j)=>h[e]=p[j]);walk(i+1,h);}
}
walk(0,fix);

const assert=(x,m)=>{if(!x)throw Error(m)};
assert(n===1728&&par["222220"]===160&&Object.keys(par).length===1,"five homogeneous placements");
assert(best===3&&wit.length===64&&wit.every(z=>z[0]===1&&z[1]===2),"compatible star/cut optimum");
assert(JSON.stringify(joint)==='{"3,3":224,"2,2":704,"3,2":640,"2,3":64,"1,2":96}',"joint distribution");
const rows=[
 ["1",0,1,21,0],["C2",1,1,13,0],["C3",0,3,9,0],["C4",1,1,7,0],
 ["C5",0,5,5,12],["C6",1,3,5,12],["C7",0,7,3,24],["C8",1,1,3,24],
 ["C9",0,9,2,36],["C10",1,5,2,36],["C12",1,3,2,48],["D2",2,1,9,0],
 ["D4",2,1,5,12],["D6",2,3,3,24],["D8",2,1,2,48]
];
for (const [, , , b, mu] of rows) if(mu)assert(b===1+Math.floor(48/mu),"index/threshold");
const oddCore=Object.fromEntries([1,3,5,7,9].map(s=>[s,rows.filter(r=>r[2]===s).map(r=>r[0])]));
assert(Object.values(oddCore).map(x=>x.length).join()==="7,4,2,1,1","odd core");
console.log(JSON.stringify({n,par,joint,best,witnessCount:wit.length,witness:wit[0],oddCore}));
