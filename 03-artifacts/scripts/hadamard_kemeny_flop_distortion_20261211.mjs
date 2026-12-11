import assert from 'node:assert/strict';
function perms(w){return w.length?[...w].flatMap((c,i)=>perms(w.slice(0,i)+w.slice(i+1)).map(x=>c+x)):[''];}
function cost(a,b){let l=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)l+=+(b.indexOf(a[i])>b.indexOf(a[j]));return l;}
for(let b=2;b<=4;b++){
 const p='0123'.slice(0,b), W=perms(p), m=new Map(W.map((r,i)=>[r,i]));
 const D=W.map(x=>W.map(y=>cost(x,y))), size=b*b,N=W.length;
 let h=0,eq=0;
 for(let q=0;q<N;q++)for(let s=0;s<N;s++)for(let t=0;t<N;t++){
  const R=[0,q,s,t],score=i=>R.reduce((z,j)=>z+D[i][j],0);
  let opt=Infinity;for(let i=0;i<N;i++)opt=Math.min(opt,score(i));
  const bestInput=Math.min(...R.map(score)), k=size+D[0][s]+D[q][t],len=size+opt;
  assert.ok((size+bestInput)*(4*b-2)<=len*(5*b-3));
  assert.ok(b*len<=(2*b-1)*k);
  if(b*len===(2*b-1)*k){
   eq++;assert.equal(s,0);assert.equal(t,q);assert.equal(q,m.get([...p].reverse().join('')));
  }
  h++;
 }
 assert.equal(eq,1);console.log({b,checked:h,equalityUpToRelabeling:eq});
}