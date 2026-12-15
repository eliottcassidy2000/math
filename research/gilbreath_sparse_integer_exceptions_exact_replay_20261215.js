function affineOK(eq,N){
 let rows=Array(N).fill(0);for(let a of eq){while(a>>>1){let k=31-Math.clz32(a);if(rows[k-1])a^=rows[k-1];else{rows[k-1]=a;break;}}if(a===1)return false;}return true;
}
function make(n){let rows=[],ids=0,gates=[];for(let d=0;d<n;d++){let row=Array.from({length:n-d},()=>ids++);rows.push(row);if(d>0)row.forEach((z,i)=>gates.push([rows[d-1][i],rows[d-1][i+1],z]));}return {rows,ids,gates};}
function fast(T,M,target){
 const hot=M.map((m,i)=>[m,i]).filter(([m])=>m&~3).map(([,i])=>i);
 const a=Array(T.ids).fill(-1);
 function run(j){
  if(j<hot.length){const i=hot[j];for(let x=0;x<4;x++)if((M[i]>>x)&1){a[i]=x;if(run(j+1))return true;}a[i]=-1;return false;}
  let E=[];
  for(let i=0;i<T.ids;i++){
   let mask=M[i];if(i===T.ids-1)mask&=1<<target;
   if(a[i]>=0){if(!(mask>>a[i]&1))return false;}
   else if(!(mask&3))return false;else if((mask&3)!==3)E.push((1<<(i+1))|Number(!!(mask&2)));
  }
  for(const gate of T.gates){
   const ids=gate.filter(i=>a[i]<0);
   if(ids.length===3){E.push(gate.reduce((b,i)=>b^(1<<(i+1)),0));continue;}
   const ok=[];
   for(let b=0;b<1<<ids.length;b++){
    const f=i=>a[i]>=0?a[i]:((b>>ids.indexOf(i))&1);
    if(Math.abs(f(gate[0])-f(gate[1]))===f(gate[2]))ok.push(b);
   }
   if(!ok.length)return false;
   for(let m=1;m<1<<ids.length;m++){
    const dot=b=>((b&m)&1)^(((b&m)>>1)&1), v=dot(ok[0]);
    if(ok.every(b=>dot(b)===v))E.push(ids.reduce((z,i,k)=>z^(((m>>k)&1)<<(i+1)),v));
   }
  }
  return affineOK(E,T.ids);
 }
 return run(0);
}
function brute(T,M){
 const z=Array(T.ids).fill(0), answer=new Set();
 function rec(i){
  if(i<T.rows[0].length){for(let x=0;x<4;x++)if(M[i]>>x&1){z[i]=x;rec(i+1);}return;}
  for(const [a,b,c] of T.gates){z[c]=Math.abs(z[a]-z[b]);if(!(M[c]>>z[c]&1))return;}
  answer.add(z.at(-1));
 }
 rec(0);return answer;
}
function test(){
 let state=8891,checks=0,cases=0;const rnd=n=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return (state>>>13)%n;};
 for(let n=2;n<=6;n++)for(let k=0;k<500;k++){
  const T=make(n), M=Array.from({length:T.ids},()=>1+rnd(3));
  for(let j=0;j<rnd(7);j++)M[rnd(T.ids)]=4+rnd(12);
  if(k%2===0){
   const x=Array(T.ids).fill(0);for(let i=0;i<n;i++)x[i]=rnd(k%4===0?4:2);
   for(const [a,b,c] of T.gates)x[c]=Math.abs(x[a]-x[b]);
   x.forEach((v,i)=>{M[i]|=1<<v;});
  }
  const B=brute(T,M);for(let t=0;t<4;t++){if(fast(T,M,t)!==B.has(t))throw Error([n,M,t]);checks++;}cases++;
 }
 return {checks,cases};
}
console.log(test());
