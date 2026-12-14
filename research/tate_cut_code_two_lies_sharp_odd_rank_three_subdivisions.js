
const wt=b=>{let w=0;while(b){b&=b-1;w++;}return w;};
function cubic(n){let E=[];for(let i=0;i<n;i++)E.push([i,n+i],[i,(i+1)%n]);for(let i=0;i<n;i++)if(n%2||i!==0&&i!==3)E.push([n+i,n+(i+2)%n]);if(n%2===0)E.push([n,n+3],[n+2,n+5]);return E;}
function check(g,E, first=false){
 let C=[],Q=[];
 for(let a=0;a<g;a++)for(let b=a+1;b<g;b++)Q.push((1<<a)|(1<<b));
 for(let x=0;x<2**(g-1);x++){
  let B=0;E.forEach(([u,v],i)=>{if(((x>>u)^(x>>v))&1)B|=1<<i;});
  if(wt(B)<=4)C.push([B,x]);
 }
 const v=[[1,1,1],[1,2,2],[1,3,4],[1,4,7],[1,5,11]];
 const S=(A,n)=>A.reduce((s,[x,r])=>s+v[n][r],0);
 const memo=new Map();
 function win(A,n){
  if(A.length<2)return true;
  if(!n||S(A,n)>2**n)return false;
  const key=n+"|"+A.flat().join(",");
  if(memo.has(key))return memo.get(key);
  const seen=new Set();
  for(const q of Q){
   let u=[],w=[];for(const [x,r] of A){const p=wt(x&q)&1;(p?w:u).push([x,r]);if(r)(p?u:w).push([x,r-1]);}
   const s=S(u,n-1),t=S(w,n-1);if(Math.max(s,t)>2**(n-1))continue;
   const k=u.flat().join(",")+"|"+w.flat().join(",");if(seen.has(k))continue;seen.add(k);
   if(win(s>=t?u:w,n-1)&&win(s>=t?w:u,n-1)){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 }
 const errors=[0];for(let i=0;i<E.length;i++){errors.push(1<<i);for(let j=0;j<i;j++)errors.push((1<<i)|(1<<j));}
 for(const e of errors){
  const A=C.map(([b,x])=>[x,2-wt(b^e)]).filter(v=>v[1]>=0);
  if(!win(A,4))return {e,weights:A.map(v=>v[1]),Ao:A};
 }
 return null;
}

const E=[];for(let u=0;u<8;u++)for(let b of [1,2,4])if(!(u&b))E.push([u,u+b]);
function subdivide(E,ids,g){
 const P=E.flatMap(([u,v],i)=>ids.includes(i)?[[u,g-3+ids.indexOf(i)],[v,g-3+ids.indexOf(i)]]:[[u,v]]);
 if(P.length!==(3*g-3)/2||P.some(([a,b])=>a===b||a<0||b<0||a>=g||b>=g))throw Error("bank");
 return P;
}
const ids=E.map(([u,v],i)=>[u,v-u,i]).filter(([u,b])=>b===4).slice(0,3).map(t=>t[2]);
for(const [g,P] of [[9,subdivide(cubic(3),[0,2,4],9)],[11,subdivide(E,ids,11)]])
 if(check(g,P))throw Error("uncovered error pattern for rank "+g);
console.log("Both finite banks decode all 79 and 121 initial error patterns with four extra reads.");
