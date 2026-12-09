// node replay.mjs
const eq=(a,b)=>String(a)===String(b);
const ck=(x,s)=>{if(!x)throw Error(s);};
const mod=(n,m)=>(n%m+m)%m;
function poly(f){
 const d=f.length,D=Array(d).fill(0);D[0]=1;
 const X=D.map((_,i)=>i===1?1:0);
 function red(a){
   a=[...a];while(a.length<d)a.push(0);
   for(let i=a.length-1;i>=d;i--)for(let j=0;j<d;j++)a[i-d+j]-=a[i]*f[j];
   return a.slice(0,d);
 }
 const add=(a,b)=>a.map((s,i)=>s+b[i]);
 const neg=a=>a.map(v=>-v);
 function mul(a,b){const c=Array(2*d-1).fill(0);for(let i=0;i<d;i++)for(let j=0;j<d;j++)c[i+j]+=a[i]*b[j];return red(c);}
 function ev(a,b){let x=Array(d).fill(0);for(let i=d-1;i>=0;i--){x=mul(x,b);x[0]+=a[i];}return x;}
 function pw(a,n){let x=D;for(let i=0;i<n;i++)x=mul(x,a);return x;}
 function cheb(n){
   let a=D.map(v=>2*v),b=X;for(let j=0;j<n;j++)[a,b]=[b,add(mul(X,b),neg(a))];return a;
 }
 return {D,X,mul,ev,cheb,pw,add,neg};
}
const aug=a=>a.reduce((s,x,j)=>s+x*2**j,0);
for(const [ell,f,fa] of [[5,[2,-3,-1],[-1,1]],[7,[2,3,-4,-1],[-1,-2,1]]]){
 const {X,D,mul,ev,cheb,pw,add,neg}=poly(f);
 ck(eq(cheb(ell),D.map(v=>2*v)),"ramified collapse");
 for(const p of [2,3,5,7,11,13]){
   const c=cheb(p), xp=pw(X,p);
   ck(c.every((v,i)=>mod(v-xp[i],p)===0),"Frobenius lift "+ell+":"+p);
   ck(aug(c)===2,"augmentation fixed");
   for(const q of [2,3,5,7,11,13])ck(eq(ev(c,cheb(q)),ev(cheb(q),c)),"commutativity");
 }
 if(ell===5){
   const v=add([3,0,0],neg(pw(X,2)));
   ck(eq(mul(v,add(D,neg(X))),D)&&aug(v)===-1,"golden square");
   ck(eq(ev(v,cheb(5)),[-1,0,0]),"Kummer twist");
   const u=add(D,X), w=add(u,neg([-1,1,1]));
   ck(aug(u)===3&&aug(w)===-2,"unit defect choices");
 }else{
   const v=add(pw(X,3),neg([-1,-2,1,1]));
   ck(aug(v)===1&&eq(ev(v,cheb(7)),D),"conductor-seven cube");
 }
}
const order=(x,m)=>{let u=x%m,k=1;while(u!==1){u=u*x%m;k++;}return k;};
ck(order(3,5)===4&&order(2,7)===3,"scalar unit residue clocks");
function mat(n,m){let a=0,b=1;for(let j=0;j<n;j++)[a,b]=[b,(a+b)%m];return [b,a,a,mod(b-a,m)];}
ck(eq(mat(240,49),[29,7,7,22])&&eq(mat(1680,49),[1,0,0,1]),"7² phase");
ck(eq(mat(2,5),[2,1,1,1])&&eq(mat(20,5),[1,0,0,1]),"matrix not killed by squaring");
const residues=Array.from({length:5},(_,t)=>t).filter(t=>t*t%5===4);
ck(eq(residues,[2,3]),"identical split special roots");
console.log("Cyclotomic pullback checks, Frobenius lifts, local unit defects and marked clocks passed.");
