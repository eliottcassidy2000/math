const counts=(p)=>{
 const q=BigInt(p),G=(q**3n-1n)*(q**3n-q)*(q**3n-q*q),G2=(q*q-1n)*(q*q-q),N=p*p+p+1;
 const s=[[0,1n],[p*p-1,G/G2],[p*p,G/(q**3n*(q-1n)**2n)],[N-3,(q-2n)*G/(6n*(q-1n)**2n)],[N-2,G/(q*(q-1n))],[N-1,G/(q*q*(q-1n))+(q*q-q)*G/(2n*(q-1n)*(q*q-1n))],[N,(q*q-1n)*G/(3n*(q**3n-1n))]];
 if(s.reduce((x,[,n])=>x+n,0n)!==q**8n||s[1][1]!==q*q*(q-1n)*(q*q+q+1n))throw Error("conjugacy count");return s
}
function countMatrices(p){
 const P=[];for(let i=1;i<p**3;i++){const v=[i%p,Math.floor(i/p)%p,Math.floor(i/p**2)];if(v.find(x=>x)===1)P.push([v,v.findIndex(x=>x)])}
 const hist={};for(let z=0;z<p**8;z++){let t=z;const M=Array.from({length:9},(_,i)=>{if(i===8)return 0;const x=t%p;t=Math.floor(t/p);return x});let w=0;
 for(const [[x,y,u],j] of P){const a=(M[0]*x+M[1]*y+M[2]*u)%p,b=(M[3]*x+M[4]*y+M[5]*u)%p,c=(M[6]*x+M[7]*y)%p,l=j===0?a:j===1?b:c;if(a!==l*x%p||b!==l*y%p||c!==l*u%p)w++}
 hist[w]=(hist[w]||0)+1;}
 for(const [w,n] of counts(p))if(BigInt(hist[w]??0)!==n)throw Error("matrix census "+JSON.stringify({p,w,n:String(n),hist}));
 return hist;
}
const mul=(a,b)=>{const z=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]+=a[i]*b[j];return z;};
function pow(a,n){let r=[1n];for(let i=0;i<n;i++)r=mul(r,a);return r;}
function local(p,t){
 const q=BigInt(p),n=p*p,A=[1n,q-1n],B=[1n,-1n],a=pow(A,n),b=pow(B,n),c=mul(pow(A,p),pow(B,n-p));
 return a.map((v,i)=>{const x=v+(q-1n)*b[i]+(t?q*(q*q-1n):-q)*c[i];if(x%q**3n)throw Error("nonintegral");return x/q**3n});
}
function testLocal(){
 const p=3,P=Array.from({length:9},(_,i)=>[i%3,Math.floor(i/3)]),out=Array.from({length:9},()=>Array(10).fill(0n));
 for(let i=0;i<3**9;i++){let a=i,S=0,U=0,V=0,w=0;for(const[x,y] of P){let v=a%3;a=Math.floor(a/3);S+=v;U+=v*x;V+=v*y;if(v)w++}
 if(S%3===0)out[U%3+3*(V%3)][w]++;}
 for(let i=0;i<9;i++)if(String(out[i])!==String(local(p,!i)))throw Error("local Fourier");
 return out.slice(0,2).map(x=>x.map(String));
}
const m3=countMatrices(3),m5=countMatrices(5),l=testLocal();
for(const p of [3,5,7,11,13]){const a=local(p,true),b=local(p,false),q=BigInt(p);if(a[0]!==1n||b[0]||b[1]||b[2]!==(q-1n)*q*q/2n||a.reduce((x,y)=>x+y)!==q**BigInt(p*p-3)||b.reduce((x,y)=>x+y)!==q**BigInt(p*p-3))throw Error("local counts");}
console.log(JSON.stringify({m3,m5,l,ternaryMinimum:String(234n*9n**8n),quinaryMinimum:String(counts(5)[1][1]*50n**24n)}));
