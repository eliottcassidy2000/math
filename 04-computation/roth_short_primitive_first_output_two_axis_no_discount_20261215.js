
let seed=81663;
const rnd=n=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n;
const mod=(x,p)=>((x%p)+p)%p;
function rank(A,p,n) {
 const basis=[];
 for(const a of A){
  let v=[...a];
  for(const [k,b] of basis){const s=v[k];if(s)for(let i=k;i<n;i++)v[i]=mod(v[i]-s*b[i],p);}
  const k=v.findIndex(x=>x!==0);if(k<0)continue;
  let z=1;while((z*v[k])%p!==1)z++;
  basis.push([k,v.map(x=>mod(x*z,p))]);
 }
 return basis.length;
}
function chk(p,d,h,A,B,k,b,HH){
 const m=p*(d-1),L=m+h-A-B,D=d*k;
 const f=Array(D+1).fill(0);f[0]=1;
 for(let j=1;j<=k;j++)for(let i=j*d;i>=0;i--) f[i]=mod(b*f[i]+(i>=d?f[i-d]:0),p);
 let V=[Array(D).fill(0)];V[0][0]=1;
 for(let n=1;n<=m+h;n++){
  const a=V.at(-1),u=[0,...a.slice(0,-1)]; const c=a[D-1];
  if(c)for(let i=0;i<D;i++)u[i]=mod(u[i]-c*f[i],p);
  V.push(u);
 }
 // Two blocks: impose both congruences with a shared, variable H.
 const Z=Array(D).fill(0),cols=[];
 for(let i=0;i<=L;i++)cols.push([...V[A+i],...Z],[...Z,...V[A+i]]);
 const r=rank(cols,p,2*D);
 if(HH){const v=Array(2*D).fill(0);HH.forEach((a,i)=>{for(let j=0;j<D;j++){v[j]=mod(v[j]+a*V[m+i][j],p);v[D+j]=mod(v[D+j]+a*V[i][j],p);}});return rank([...cols,v],p,2*D)===r;}
 for(let i=0;i<=h;i++)cols.push([...V[m+i],...V[i]]);
 return h+1+r-rank(cols,p,2*D);
}
let checked=0,eq=0,first=null;
for(let n=0;n<2900;n++){
 const p=[3,5,7,11,13][rnd(9)%5],d=2+rnd(p-2),h=rnd(p),m=p*(d-1),b=1+rnd(p-1);
 if(m+h<2)continue;
 let T=Math.max(2,h+1)+rnd(m+h-Math.max(2,h+1)+1),A=1+rnd(T-1),B=T-A,L=m+h-T;
 let k=Math.ceil((p+L+1)/d);
 if(k<=p){if(chk(p,d,h,A,B,k,b)!==0)throw Error("strict-cap counterexample");checked++;}
 if((p+L)%d===0){
   k=(p+L)/d;
   let a=chk(p,d,h,A,B,k,b);eq++;if(a&&!first)first={p,d,h,A,B,k,b,a};
 }
}
console.log(JSON.stringify({checked,eq,first}));
if(!chk(5,3,4,6,1,4,2,[3,0,0,1,0]))throw Error("explicit equality mark failed");
