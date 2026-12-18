"use strict";
// Independent modular coefficient test for the iterated Cartier determinant.
function check(p,r,d,seed) {
 const m=p**r,b=m;
 const enc=x=>x.reduceRight((s,t)=>s*b+t,0), target=b**d-1;
 const mod=x=>(x%p+p)%p;
 const es=(s,t)=>t===1?[[s]]:Array.from({length:s+1},(_,i)=>es(s-i,t-1).map(v=>[i,...v])).flat();
 function small(n,k){let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return a;}
 function multi(v) {let c=1, rr=r; v=[...v];while(rr--){let n=p-1;for(let i=0;i<d;i++){const k=v[i]%p;if(k>n)return 0;c=mod(c*small(n,k));n-=k;v[i]=Math.floor(v[i]/p);}}return c;}
 const all=es(m,d), maps=Array.from({length:d},(_,i)=>new Map(all.map(a=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return [a.join(","),a.includes(m)?Number(a[i]===m):seed%p]})));
 const terms=es(m-1,d).map(a=>[a,enc(a),multi(a)]).filter(x=>x[2]);
 const M=maps.map(f=>Array.from({length:d},(_,j)=>terms.map(([a,e,c])=>{const v=[...a];v[j]++;return [e,mod(c*f.get(v.join(",")))];}).filter(x=>x[1])));
 function canAdd(a,c){for(let i=0;i<d;i++,a=Math.floor(a/b),c=Math.floor(c/b))if(a%b+c%b>=b)return false;return true;}
 function walk(cols,row,V,sign) {
  if(row===d-1){const j=cols[0];let v=0;for(const [n,c] of M[row][j])v+=c*(V.get(target-n)??0);return mod(sign*v);}
  let s=0;cols.forEach((j,i)=>{const W=new Map();for(const [n,c] of M[row][j])for(const [v,g] of V)if(canAdd(v,n))W.set(v+n,mod((W.get(v+n)??0)+g*c));s+=walk(cols.filter((_,k)=>k!==i),row+1,W,i%2?-sign:sign);});return mod(s);
 }
 const got=walk(Array.from({length:d},(_,i)=>i),0,new Map([[0,1]]),1);
 if(got!==1)throw Error(JSON.stringify({p,r,d,got}));
}
for(const [p,r,d] of [[2,3,4],[3,2,4],[3,3,3],[5,2,3],[7,1,4],[11,1,3]])for(let seed=1;seed<=3;seed++)check(p,r,d,seed);
console.log("18 modular mixed-form tests: coefficient 1");
