const assert=require('node:assert/strict');
const j=22,b=j-1,n=1<<b,M=n-1,start=424712;
function valid(x,d){let u=x|(d<<b),v=u;for(let k=1;k<j;k++){u^=(u|v)<<1;v^=(v<<1)|u;}return !((v>>>b)&1);}
const nxt=(x,d)=>(x>>>1)|(d<<(b-1));
const back=new Uint8Array(n),q=[start];back[start]=1;
for(let i=0;i<q.length;i++){const x=q[i],d=x>>>(b-1),y0=(x<<1)&M;for(let y=y0;y<=y0+1;y++)if(!back[y]&&valid(y,d)){back[y]=1;q.push(y);}}
assert.equal(q.length,151344);
const words=[];
for(let k=0;k<2;k++){
 assert.ok(valid(start,k)&&back[nxt(start,k)]);
 let word=""+k,u=nxt(start,k);
 while(u!==start){
  const ok=[0,1].filter(d=>valid(u,d)&&back[nxt(u,d)]);
  assert.equal(ok.length,1);assert.ok(word.length<200);
  const d=ok[0];u=nxt(u,d);word+=d;
 }
 words.push(word);
}
assert.deepEqual(words,["0100001101111001100","11010100000001011111000110011110011000100001101111001100"]);
console.log(words.map(w=>[w.length,w.split("1").length-1]));
