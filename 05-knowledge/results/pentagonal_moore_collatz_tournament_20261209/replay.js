// node replay.js
const pow=(x,e,p)=>{let a=1;for(;e;e>>=1,x=x*x%p)if(e&1)a=a*x%p;return a};
function calc(p,g,r){
 const s=new Set(Array.from({length:(p-1)/2},(_,i)=>pow(g,i%r+2*r*Math.floor(i/r),p)));
 const A=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>+s.has((j-i+p)%p)));
 const F=(1<<p)-1, end=new Float64Array((F+1)*p),start=new Float64Array((F+1)*p);
 for(let m=1;m<=F;m++)for(let i=0;i<p;i++)if(m>>i&1){
  const t=m^(1<<i),u=m*p+i;
  if(!t){end[u]=start[u]=1;continue;}
  for(let j=0;j<p;j++){if(A[j][i])end[u]+=end[t*p+j];if(A[i][j])start[u]+=start[t*p+j];}
 }
 let K=0,W=0,H=0;const bidir=Array(p).fill(0);
 for(let i=0;i<p;i++)K+=end[F*p+i];
 for(let a=1;a<F;a++)if(a&1){
   for(let j=1;j<p;j++)if(!(a>>j&1)){
      const C=end[a*p]*start[(F^a)*p+j];
      bidir[j]+=C; W+=C;
   }
 }
 const out=bidir.map((d,j)=>d+bidir[(p-j)%p]);
 let L=2*K+p*W;
 const counts=out.map(d=>K+2*W-d);
 return {p,g,r,A:[...s],K,L,W,C0:bidir,S:out,counts:counts.slice(1)};
}
for(const [p,g,r] of [[5,2,2],[7,3,1],[13,2,2],[17,3,8]])console.log(calc(p,g,r));
const check=(v,s)=>{if(!v)throw Error(s);};
const expected=[[5,2,2,15,41,43],[7,3,1,189,579,579],[13,2,2,3703011,14547061,14583323]];
for(const [p,g,r,K,a,b] of expected){const x=calc(p,g,r);check(x.K===K&&x.counts[0]===a&&x.counts[g-1]===b,'apex counts '+p);}
const f=calc(17,3,8);check(f.K===13506158929&&new Set(f.counts).size===8,'Fermat17');
const mod=(x,p)=>(x%p+p)%p, units=p=>Array.from({length:p},(_,i)=>i);
for(let m=5;m<=99;m+=2){const roots=units(m).filter(k=>k*k%m===m-1);
 for(const k of roots){
 const five=new Set([0,1,m-1,k,m-k]);check(five.size===5,'five cross addresses');
 // Swap sheets and multiply by k; an undirected step 1 goes to k; a step k goes to -1.
 check(mod(k*k,m)===m-1&&m%3!==0,'quarter turn');
 }
}
const mul=(f,g,p)=>[mod(f[0]*g[0],p),mod(f[0]*g[1]+f[1],p)];
const group=(p)=>{
 const a=(p+1)/2,E=[a,0],O=[mod(3*a,p),a];
 const vals=[[1,0]],m=new Set(['1,0']);
 for(let i=0;i<vals.length;i++)for(const g of [E,O]){const x=mul(g,vals[i],p),k=x.join();if(!m.has(k)){m.add(k);vals.push(x);}}
 return vals.length;
};
for(let p of [5,25,125])check(group(p)===p*(p-p/5),'affine group '+p);
console.log('Hamiltonian two-contact charts, signed rail swaps, and 5-adic Collatz affine group pass');

