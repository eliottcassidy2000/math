// Exact finite replay of the polynomial chart identities in README.md.
const one=[1n], t=[-1n,1n],zero=[];
function norm(a){while(a.length&&a.at(-1)===0n)a.pop();return a}
function eq(a,b){return String(norm(a.slice()))===String(norm(b.slice()))}
function add(a,b){return norm(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n)))}
function sc(a,c){return norm(a.map(x=>x*c))}
function mul(a,b){let z=Array(a.length+b.length).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]+=a[i]*b[j];return norm(z)}
function psi(a,p){let z=Array(a.length*p).fill(0n);for(let i=0;i<a.length;i++)z[i*p]=a[i];return norm(z)}
const qInt=p=>Array(p).fill(1n), pp=[2,3,5,7,11], C=19n, h0=[31n,-12n,8n,0n,4n], H=add([C],mul(t,h0));
const d=(p)=>mul(t,qInt(p));
const c=p=>BigInt(p%5-2);
const b=p=>add(sc(d(p),c(p)),add(psi(H,p),sc(mul(H,qInt(p)),-1n)));
const ex=(bp,bq,p,q)=>add(psi(bq,p),mul(bp,psi(qInt(q),p)));
let squares=0;
for(const p of pp){
 if(!eq(add(b(p),sc(add(psi(H,p),sc(mul(H,qInt(p)),-1n)),-1n)),sc(d(p),c(p))))throw Error("normal form")
 for(const q of pp)if(p<q){
  if(!eq(psi(t,p*q),mul(t,mul(qInt(p),psi(qInt(q),p)))))throw Error("Tate");
  if(!eq(ex(b(p),b(q),p,q),ex(b(q),b(p),q,p)))throw Error("square");
  if(!eq(ex(b(p),b(q),p,q),add(sc(d(p*q),c(p)+c(q)),add(psi(H,p*q),sc(mul(H,qInt(p*q)),-1n)))))throw Error("composite");
  squares++;
 }
}
const corrupt=add(b(2),[0n,1n,1n]);
if(eq(ex(corrupt,b(3),2,3),ex(b(3),corrupt,3,2)))throw Error("missed inconsistent relocation");
console.log({exactPrimeSquares:squares,normalForms:pp.length,hostileRejection:true});
