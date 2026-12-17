// node research/gauss-gilbreath-joint-minimum-mirror-distance-replay.js
let N=0,out=[];
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
for(const [m,n] of [[7,7],[8,7],[8,8],[9,8],[9,9]]){
 const K=1<<m,k=n>>1,words=[];
 for(let U=0;U<K;U++)if(pop(U)===n)for(let A=U;A;A=(A-1)&U)if(pop(A)===k&&((n&1)||A<(U^A))){
  const S=[];for(let s=(U-1)&U;;s=(s-1)&U){if((s&A)===A||(s&(U^A))===(U^A))S.push(s);if(!s)break}
  words.push({U,A,S});
 }
 let D=Infinity,ds=Infinity,diff=Infinity;
 for(let j=0;j<words.length;j++)for(let i=0;i<j;i++){
  const a=words[i],b=words[j];N++;const d=a.S.length+b.S.length-2*a.S.filter(s=>b.S.includes(s)).length;
  D=Math.min(D,d);if(a.U===b.U)ds=Math.min(ds,d);else diff=Math.min(diff,d);
 }
 out.push([m,n,words.length,D,ds,diff]);
}
if(N!==97580 || JSON.stringify(out)!=='[[7,7,35,14,14,null],[8,7,280,14,14,28],[8,8,35,28,28,null],[9,8,315,28,28,44],[9,9,126,30,30,null]]')throw Error('replay');
console.log({N,out});