// Literal projective report counts, normalization images, and contact arithmetic.
const cases=[[3,1],[3,2],[3,3],[3,4],[5,1],[5,2],[5,3],[7,1],[7,2],[7,3],[11,2],[13,2],[17,1],[17,2],[19,2]];
for(const [p,k] of cases){
 const q=p**k,M=x=>((x%q)+q)%q,sq=x=>M(x*x),four=x=>sq(sq(x));
 const pts=[...Array.from({length:q},(_,i)=>[i,1]),...Array.from({length:q/p},(_,i)=>[1,p*i])];
 let reports=0;
 for(const [a,z] of pts){
  const t=four(a+z),u=M(64*M(a*z)*sq(a-z));
  for(const [x,y] of pts)if(M(t*sq(x-y)+u*M(x*y))===0)reports++;
 }
 function inv(x){let a=x,b=q,i=1,j=0;while(b){let t=Math.floor(a/b);[a,b]=[b,a-t*b];[i,j]=[j,i-t*j];}if(a!==1)throw Error("unit");return M(i);}
 const nrm=(a,b)=>b%p?[M(a*inv(b)),1]:[1,M(b*inv(a))];
 const lifts=new Set(pts.map(([a,b])=>[...nrm(M(-a*a),M(b*b)),...nrm(four(a-b),four(a+b))].join(","))).size;
 const nodes=[1,7].includes(p%8)?3:1,s=p%4===1?nodes:0,t=nodes-s;
 const pred=(p+1-2*s)*p**(k-1)+s*p**(k-1)*(1+(k-1)*(p-1))+t*p**(2*Math.floor(k/2));
 if(reports!==pred||lifts!==(p+1)*p**(k-1)-s)throw Error("node count");
 console.log(p,k,reports,lifts);
}
for(const [N,full,pure] of [[20,17,16],[36,47,39],[1728,3325,2524]]){
 const ds=Array.from({length:N-1},(_,i)=>i+2).filter(d=>N%d===0);
 const pp=(d,p)=>{while(d%p===0)d/=p;return d===1};
 const count=ds.reduce((s,d)=>s+N/d-1,0);
 const one=ds.filter(d=>[2,3,5].some(p=>pp(d,p))).reduce((s,d)=>s+N/d-1,0);
 if(count!==full||one!==pure)throw Error("aliquot mass numerator");
}
