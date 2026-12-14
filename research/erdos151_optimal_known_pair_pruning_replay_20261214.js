// Replay for erdos151_optimal_known_pair_pruning_by_residual_cut_20261214.md
let seed=748731;
function R(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;}
let checked=0, strictImprovements=0;
for(let trial=0;trial<800;trial++){
 const p=1+R(4),n=1+R(4), b=Array.from({length:p},()=>Array.from({length:n},()=>R(7)<5?1:0));
 const LP=Array(p).fill(1), LN=Array(n).fill(0), D=[],a=b.map(row=>row.map(x=>x&&R(2))),nn=Array(n).fill(0);
 for(let i=0;i<p;i++)for(let j=0;j<n;j++)if(a[i][j]){D.push([i,p+j]);LP[i]++;LN[j]++;}
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(R(5)===0){D.push([p+i,p+j]);LN[i]++;LN[j]++;nn[i]++;nn[j]++;}
 for(let i=0;i<p;i++)for(let j=i+1;j<p;j++)if(R(7)===0){D.push([i,j]);LP[i]++;LP[j]++;}
 if(D.length>15)continue;
 for(let k=0;k<p;k++)LP[k]+=R(4);
 for(let k=0;k<n;k++)LN[k]+=R(4);
 const X=LN.reduce((x,y)=>x+y,0),aa=a.flat().reduce((x,y)=>x+y,0);
 let best=Infinity,base=Infinity,mu=Infinity;
 for(let T=0;T<1<<p;T++){
  let z=0;for(let i=0;i<p;i++)if(!(T>>i&1))z+=LP[i]-1-a[i].reduce((x,y)=>x+y,0);
  for(let j=0;j<n;j++){let t=0,s=LN[j]-nn[j];for(let i=0;i<p;i++){s-=a[i][j];if(T>>i&1)t+=b[i][j]-a[i][j];}z+=Math.min(t,s);}mu=Math.min(mu,z);
 }
 for(let C=0;C<1<<D.length;C++){
  const S=[...LP,...LN];let q=0;
  for(let k=0;k<D.length;k++)if(C>>k&1){q++;S[D[k][0]]--;S[D[k][1]]--;}
  let Q=Infinity;
  for(let T=0;T<1<<p;T++){
   let z=0;for(let i=0;i<p;i++)if(!(T>>i&1))z+=S[i]-1;
   for(let j=0;j<n;j++){let t=0;for(let i=0;i<p;i++)if(T>>i&1)t+=b[i][j];z+=Math.min(t,S[p+j]);}
   Q=Math.min(Q,z);
  }
  const val=2*q+S.slice(p).reduce((x,y)=>x+y,0)+Q;best=Math.min(best,val);if(!C)base=val;
 }
 if(best!==X+aa+mu)throw Error(JSON.stringify({p,n,b,D,LP,LN,best,X,aa,mu}));
 checked++;if(best<base)strictImprovements++;
}
if(checked!==800||strictImprovements!==110)throw Error("profile");
console.log({checked,strictImprovements});
