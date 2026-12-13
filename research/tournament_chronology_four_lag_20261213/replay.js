function run(D) {
 const B=2*D.length, H=2*B, allowed=new Set(D);
 const edges=[]; const start={t:0,a:[],bad:false,parent:-1}, seen=new Set(), queue=[start];
 const slots=new Map();const key=s=>[Math.min(s.t,B),+s.bad,...s.a].join(",");
 seen.add(key(start)); slots.set(key(start),0);
 for(let z=0;z<queue.length;z++){
 const s=queue[z];edges[z]=[]; 
 if(s.bad&&s.a.every((d,j)=>d<s.a.length-j)){const w=[];for(let i=z;queue[i].parent>=0;i=queue[i].parent)w.push(queue[i].t-1+queue[i].a.at(-1));return {w:w.reverse(),states:seen.size};}
 for(let d=-Math.min(s.t,B);d<=B;d++){
 let ok=true;
 for(let j=0;j<s.a.length;j++){
 const gap=s.a.length-j, delta=s.a[j]-gap-d;
 if(delta===0||(delta>0&&!allowed.has(delta)&&!allowed.has(gap))){ok=false;break}
 }
 if(!ok)continue;
 // At the next cut, each label strictly below nextCut-B has passed
 // its last possible opportunity; ensure that label was actually used.
 if(s.t>=B && d!==-B && !s.a.some((e,j)=>e===s.a.length-j-B))continue;
 let u={t:s.t+1,a:[...s.a,d].slice(-H),bad:s.bad||d!==0,parent:z};
 let h=key(u);if(!seen.has(h)){seen.add(h);slots.set(h,queue.length);queue.push(u);}edges[z].push(slots.get(h));
 }
 }
 const indeg=queue.map(()=>0);let bad=0;for(let z=0;z<queue.length;z++)if(queue[z].bad){bad++;for(const v of edges[z])indeg[v]++}const peel=[];for(let z=0;z<queue.length;z++)if(queue[z].bad&&indeg[z]===0)peel.push(z);for(let k=0;k<peel.length;k++)for(const v of edges[peel[k]])if(--indeg[v]===0)peel.push(v);return {states:seen.size,infinite:peel.length!==bad, bad};
}
const cases=[
 [[3],22],[[4,5],525],[[5,6,7],15345],[[6,7,8,9],601184],
];
for(const [D,n] of cases){
 const r=run(D);
 if(r.w||r.infinite||r.states!==n)throw Error(JSON.stringify([D,r]));
 console.log(D.join(","),r.states,r.bad);
}
const obstructions=[
 [[1],[1,0]],[[2],[1,2,0]],[[3,4],[1,2,3,4,0]],
 [[3,5],[1,3,5,0,2,4]],[[4,5,6],[1,2,3,4,5,6,0]],
 [[4,5,7],[1,2,4,5,7,0,10,3,13,6,8,9,11,12]],
 [[3,6,7,8],[2,3,7,0,4,5,8,9,1,6]],
 [[4,6,7,8],[1,2,3,4,5,6,7,8,0]],
 [[5,6,7,8],[1,2,3,4,5,6,7,8,0]],
];
for(const [D,w] of obstructions){
 if(!w.some((x,i)=>x!==i)||w.slice().sort((a,b)=>a-b).some((x,i)=>i!==x))throw Error("not a witness permutation");
 for(let i=0;i<w.length;i++)for(let j=i+1;j<w.length;j++)
   if(w[i]>w[j]&&!D.includes(w[i]-w[j])&&!D.includes(j-i))throw Error("forced conflict");
}
function subsets(max,k,lo=1){
 if(!k)return [[]];
 return Array.from({length:Math.max(0,max-lo+1)},(_,i)=>lo+i).flatMap(a=>subsets(max,k-1,a+1).map(t=>[a,...t]));
}
for(let k=1;k<=4;k++)for(const D of subsets(2*k,k))
 if(!obstructions.some(([Q])=>Q.every(d=>D.includes(d))))throw Error("lower bound gap: "+D);
console.log("all 4 lower bounds covered");
