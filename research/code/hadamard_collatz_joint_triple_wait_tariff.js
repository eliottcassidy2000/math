function zeroTriple(B,K){
 const P=Array.from({length:B+1},(_,i)=>2**(B-i));
 const ends=new Map;const q=[[0,0,0,0,0]],prev=[[-1,0,0,0]],seen=new Set([q[0].join()]);
 for(let i=0;i<q.length;i++){
  let [a,b,d,c,e]=q[i];
  if(i&&c===0&&e===0){let path=[];for(let j=i;j>0;j=prev[j][0])path.unshift(prev[j].slice(1));ends.set([a,b,d].join(),path);continue;}
  let t=B-a-b-d;
  if(i===0){ // up to relabeling, sort the first mark counts
   for(let u=0;u<=Math.min(t,K-a);u++)for(let v=u+1;v<=Math.min(t-u,K-b);v++)for(let w=v+1;w<=Math.min(t-u-v,K-d);w++){
    let x=P[b]-P[b+v]-P[a]+P[a+u], y=P[d]-P[d+w]-P[a]+P[a+u];
    if(x%3||y%3)continue;
    let z=[a+u,b+v,d+w,2*x/3,2*y/3],key=z.join();if(!seen.has(key)){seen.add(key);q.push(z);prev.push([i,u,v,w])}
   }
  } else {
   for(let u=0;u<=Math.min(t,K-a);u++)for(let v=0;v<=Math.min(t-u,K-b);v++)for(let w=0;w<=Math.min(t-u-v,K-d);w++){
    let x=c+P[b]-P[b+v]-P[a]+P[a+u], y=e+P[d]-P[d+w]-P[a]+P[a+u];
    if(x%3||y%3)continue;
    let z=[a+u,b+v,d+w,2*x/3,2*y/3],key=z.join();if(!seen.has(key)){seen.add(key);q.push(z);prev.push([i,u,v,w])}
   }
  }
 }
 return {B,K,states:q.length,ends:[...ends]};
}

function tripleSeams(g,h,B){
 const K=h+B,P=Array.from({length:K+1},(_,i)=>2**(K-i));
 const init=[0,g,h,0,0],q=[init],seen=new Set([init.join()]),par=[[-1,0,0,0]],out=new Map;
 for(let i=0;i<q.length;i++){
  const [a,b,d,c,e]=q[i],t=B-(a+b+d-g-h);
  if(i&&c===0&&e===0){
   if(new Set([a,b,d]).size===3){let z=[a,b,d].sort((a,b)=>a-b),old=g%2+(h-g)%2+h%2,ne=z[0]%2===z[1]%2&&z[1]%2===z[2]%2?0:2;
   let charge=(a+b+d-g-h)-14-(ne-old)/2;let key=[a+b+d-g-h,a,b-g,d-h,charge].join();
   if(!out.has(key)){let path=[];for(let j=i;j>0;j=par[j][0])path.unshift(par[j].slice(1));out.set(key,path)}
   }
   continue;
  }
  for(let u=0;u<=t;u++)for(let v=0;v<=t-u;v++)for(let w=0;w<=t-u-v;w++){
   if(!u&&!v&&!w&&!c&&!e)continue;
   let x=c+P[b]-P[b+v]-P[a]+P[a+u],y=e+P[d]-P[d+w]-P[a]+P[a+u];
   if(x%3||y%3)continue;
   let z=[a+u,b+v,d+w,2*x/3,2*y/3],key=z.join();if(!seen.has(key)){seen.add(key);q.push(z);par.push([i,u,v,w]);}
  }
 }
 return {states:q.length,out:[...out]};
}
const low=zeroTriple(29,29), cap11=zeroTriple(30,11), cap12=zeroTriple(30,12);
if(low.ends.length||low.states!==591357||cap11.ends.length||cap12.ends.length!==1||cap12.ends[0][0]!=="12,10,8")throw Error("first zero");
let n=0;for(let h=2;h<=14;h++)for(let g=1;g<h;g++){const r=tripleSeams(g,h,16);n+=r.states;if(r.out.length)throw Error("short triple seam "+g+","+h)}
if(n!==2267350)throw Error("state-count "+n);
console.log({low:low.states,cap11:cap11.states,cap12,shortSeamStates:n});
