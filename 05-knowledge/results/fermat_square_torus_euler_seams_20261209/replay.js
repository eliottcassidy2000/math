
const ck=(x,m)=>{if(!x)throw Error(m)};
function powmod(a,r,m){let t=1n;while(r){if(r&1n)t=t*a%m;a=a*a%m;r>>=1n}return t}
const M=n=>2n**(2n**BigInt(n-1));
const F=n=>M(n)**2n+1n;
function sqrt(a){let v=BigInt(Math.floor(Math.sqrt(Number(a))));while(v*v>a)v--;while((v+1n)**2n<=a)v++;return v}
const prime=n=>{for(let d=2n;d*d<=n;d++)if(n%d===0n)return false;return n>1n}
function seam(n,p){
 let b=M(n)%p,a=p;ck(F(n)%p===0n,"divisor");
 while(b*b>p)[a,b]=[b,a%b];
 const c=sqrt(p-b*b);ck(b*b+c*c===p,"square basis");
 const y=(b+M(n)*c)%p===0n?c:-c;
 ck((b+M(n)*y)%p===0n,"oriented seam");
 return [n,p,b,y,b+c].map(String);
}
let cases=[];
for(let D=2;D<=12;D+=2)for(let s=1;s<=8;s++)for(let a=3n;a<=1201n;a+=2n){
 let L=a**BigInt(D)+2n**BigInt(D*s)-1n;
 let w=L/a;if(L%a||w&(w-1n))continue;
 let r=w.toString(2).length-1;
 let ok=D===2?((r===2*s&&a===2n**BigInt(2*s)-1n)||(s>=2&&r===s+1&&(a===2n**BigInt(s)-1n||a===2n**BigInt(s)+1n))):D===4&&s===1&&((a===3n&&r===5)||(a===5n&&r===7));
 ck(ok,"classified seam");cases.push([D,s,Number(a),r]);
}
ck(powmod(2n,32n,641n)===640n,"Euler mod 641");
ck(powmod(2n,24n,97n)===96n&&powmod(2n,8n,97n)!==96n,"97 order");
ck(prime(641n)&&prime(6700417n)&&prime(274177n),"small factors prime");
let w=1n;
for(let n=0;n<=4;n++){let fn=2n**(1n<<BigInt(n))+1n;ck(prime(fn),"first primes");w*=fn}
ck(w===F(5)-2n,"Fermat coprimality product");
const mod=(x,m)=>(x%m+m)%m;
let spectra=[];
for(const m of [17,257,221,697]){
 const root=Array.from({length:m},(_,i)=>i).find(i=>mod(i*i,m)===m-1);
 const exact=new Map();
 for(let k=0;k<m;k++){
   const vv=[k,-k,root*k,-root*k].map(i=>mod(i,m)).sort((a,b)=>a-b);
   const key=vv.join(",");exact.set(key,(exact.get(key)||0)+1);
 }
 ck(exact.size===(m-1)/4+1&&[...exact.values()].every(x=>x===1||x===4),"degree sizes");
 let maxError=0;const numerical=[...exact.keys()].map(key=>key.split(",").map(Number).reduce((r,j)=>r+Math.cos(2*Math.PI*j/m),0)).sort((a,b)=>a-b);
 for(let i=1;i<numerical.length;i++)ck(numerical[i]-numerical[i-1]>1e-12,"spectral orbit split");
 spectra.push([m,root,exact.size]);
}
const out={eulerBoundedCases:cases.length,negativeControls:[97,641],basis:[seam(5,641n),seam(5,6700417n),seam(6,274177n),seam(7,59649589127497217n)],spectra};
console.log(JSON.stringify(out));
