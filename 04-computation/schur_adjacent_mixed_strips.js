// Node.js. Actual CRT representatives and orbit labels, not a matching search.
const gcd=(a,b)=>b?gcd(b,a%b):a;
const need=(b,m)=>{if(!b)throw Error(m);};
function bank(P,D){
 const labels=new Int32Array(P*D).fill(-1), reps=[];
 for(let x=1;x<P;x++)if(gcd(x,P)===1)for(let w=0;w<D;w++)if(gcd(w,D)===1){
  if(labels[x*D+w]>=0)continue;
  const j=reps.length;reps.push([x,w]);
  let y=x,v=w;
  do{labels[y*D+v]=j;y=2*y%P;v=2*v%D;}while(y!==x||v!==w);
 }
 return {reps,key:(x,w)=>labels[x*D+w]};
}
function check(p,D,J){
 const levels=[0,1,2].map(r=>bank(p**(J+r),D)), B=bank(p,D);
 const half=new Int8Array(B.reps.length).fill(-1);
 for(let j=0;j<half.length;j++)if(half[j]<0){
  const [x,w]=B.reps[j], k=B.key(p-x,w);need(k>=0&&k!==j,"fixed sign");
  half[j]=0;half[k]=1;
 }
 const seen=[null,new Set(),new Set()];
 for(const [z,w] of levels[0].reps){
  const w2=(w%2?w+D:w)/2;
  const r=1+half[B.key(z%p,w2)], P=p**(J+r);
  const x=z,y=(p**r-1)*z%P;
  need((x+y)%P===p**r*z && (2*w2)%D===w,"failed Schur equality");
  for(const u of [x,y]){
   const k=levels[r].key(u,w2);
   need(k>=0&&!seen[r].has(k),"reused or missing orbit");
   seen[r].add(k);
  }
 }
 need(seen[1].size===levels[1].reps.length&&seen[2].size===levels[2].reps.length,"uncovered orbit");
 return levels.map(v=>v.reps.length);
}
const sizes=[check(7,127,2),check(73,7,1),check(23,1,1)];
need(JSON.stringify(sizes)===JSON.stringify([[252,252,252],[48,48,48],[2,2,2]]),"unexpected sizes");
