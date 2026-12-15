'use strict';
console.log((()=>{
function test(p,a,r,j){
 const P=BigInt(p),O=P**25n,mod=x=>(x%O+O)%O, pe=p**a;
 const pow=(a,b)=>{let x=1n;while(b){if(b&1n)x=mod(x*a);a=mod(a*a);b>>=1n}return x};
 const e=[0n],gen=BigInt(p===7?3:2);
 for(let i=1;i<p;i++){let t=pow(BigInt(i),P**24n);e[i]=pow(t,BigInt(j))}
 const V=Array.from({length:p**r},(_,i)=>Array.from({length:r},()=>{let x=i%p;i=i/p|0;return x}));
 const U=V.filter(v=>v.find(x=>x)===1),marks=[...U.map(v=>[0,v,1]),...Array.from({length:a},(_,i)=>V.map(v=>[p**(a-i-1),v,i+1])).flat()];
 const X=marks.map(([u,v,i])=>marks.map(([w,y])=>{
   let b=(u*w+v.reduce((s,x,t)=>s+x*y[t],0)*pe/p)%pe;
   return b&&b%(pe/p)===0?P**BigInt(i-1)*e[b/(pe/p)]:0n;
 }));
 const order=x=>{if(!x)return 25;let v=0;while(x%P===0n){x/=P;v++}return v};
 const inv=x=>{let a=x,b=O,u=1n,v=0n;while(b){let h=a/b;[a,b]=[b,a%b];[u,v]=[v,u-h*v]}return mod(u)};
 let obs=[];
 for(let i=0;i<X.length;i++){
  let w=25,b,c;for(let k=i;k<X.length;k++)for(let l=i;l<X.length;l++){let z=order(X[k][l]);if(z<w){w=z;b=k;c=l}}
  if(w===25)throw Error("precision");
  [X[i],X[b]]=[X[b],X[i]];for(let k=0;k<X.length;k++)[X[k][i],X[k][c]]=[X[k][c],X[k][i]];
  const z=P**BigInt(w),v=inv(X[i][i]/z);for(let l=i;l<X.length;l++)X[i][l]=mod(X[i][l]*v);
  for(let k=i+1;k<X.length;k++){let u=X[k][i]/z;for(let l=i;l<X.length;l++)X[k][l]=mod(X[k][l]-u*X[i][l]);}
  obs.push(w);
 }
 let expected=[];function walk(idx,total,newest){if(idx===r){if(total%(p-1)===j)expected.push((total-j)/(p-1));for(let b=1;b<p;b++)if((total+b)%(p-1)===j)for(let i=0;i<a;i++)expected.push(i+(total+b-j)/(p-1));return}
 for(let b=0;b<p;b++)walk(idx+1,total+b,false)}
 walk(0,0,false);expected.sort((a,b)=>a-b);
 if(expected.join()!==obs.join())throw Error(JSON.stringify({p,a,r,j,expected,obs}));
 return [p,a,r,j,obs.length,obs.slice(-5)];
}
return [[3,1,2],[3,2,0],[3,2,1],[3,2,2],[3,3,1],[3,3,2],[3,4,1],[5,2,1],[5,2,2],[5,3,1],[5,4,1],[7,2,1],[7,3,1]].flatMap(([p,a,r])=>Array.from({length:p-2},(_,j)=>test(p,a,r,j+1)));

})());
