
function data(A){
 const n=A.length,all=(1<<n)-1;
 const E=Array.from({length:all+1},()=>new Int32Array(n)),S=Array.from({length:all+1},()=>new Int32Array(n)),H=new Int32Array(all+1);H[0]=1;
 for(let z=1;z<=all;z++)for(let i=0;i<n;i++)if(z>>i&1){let r=z^(1<<i);if(!r)E[z][i]=S[z][i]=1;else for(let j=0;j<n;j++)if(r>>j&1){if(A[j]>>i&1)E[z][i]+=E[r][j];if(A[i]>>j&1)S[z][i]+=S[r][j];}H[z]+=E[z][i];}
 return {all,E,S,H};
}
function coreRead(A){
 const {all,E,S,H}=data(A),r=all^1,b=H[r];
 let K=b;
 for(let m=r;m;m=(m-1)&r)for(let i=0;i<A.length;i++)if(A[i]&1)K+=E[m][i]*H[r^m];
 return [H[all],b,K,S[all][0]];
}

const fixture=[1978,2012,2025,2032,2020,1986,769,1344,1536,1152,64];
if(coreRead(fixture).join()!=="1999,195,2386,156")throw Error("wrong physical packet");
const gcd=(a,b)=>b?gcd(b,a%b):a, mod=(a,m)=>(a%m+m)%m;
function val(x,p,e){let j=0;while(j<e&&x%p===0){j++;x/=p;}return j;}
function order(m){if(m===1)return 1;let x=2%m,k=1;while(x!==1){x=x*2%m;k++;}return k;}
function step(M,b,K){
 const G=gcd(M,b),L=order(G/gcd(G,K));
 let v=1,n=M;
 for(let p=3;p<=n;p+=2)if(n%p===0){
  let e=0;while(n%p===0){n/=p;e++;}
  const s=val(K,p,e),t=val(b,p,e);
  v*=p**(Math.min(s,t)+Number(p===3&&s<t&&t<e&&L%3**(t-s)===0));
 }
 return {v,L,G};
}
function orbit(M,b,K,H){
 const pack=(x,y)=>x*M+y, S=new Set([pack(K,H)]),todo=[pack(K,H)];
 for(let i=0;i<todo.length;i++){
  const z=todo[i],x=Math.floor(z/M),y=z%M;
  for(const w of [pack(2*x%M,y),pack(mod(4*x-b,M),(y+2*x)%M)])if(!S.has(w)){S.add(w);todo.push(w);}
 }
 const r=new Map();for(const z of S){const x=Math.floor(z/M),y=z%M;if(!r.has(x))r.set(x,[]);r.get(x).push(y);}
 return r;
}
let s=17;function rnd(n){s=(Math.imul(s,1664525)+1013904223)>>>0;return (s>>>10)%n;}
for(let i=0;i<2000;i++){
 const M=3+2*rnd(40),b=rnd(M),K=rnd(M),H=rnd(M);
 const {v,L,G}=step(M,b,K), x=orbit(M,b,K,H);
 if(x.size!==L*M/G)throw Error("horizontal");
 for(const Y of x.values())if(Y.length!==M/v||Y.some(y=>mod(y-Y[0],v)))throw Error("vertical");
}
const G=orbit(117,195%117,2386%117,1999%117);
if(G.get(2386%117).length!==39||G.get(2386%117).some(h=>(h-1999)%3))throw Error("physical residue case");
console.log({checks:2000,coupling:step(117,195,2386),horizontal:G.size,vertical:G.get(2386%117).length});
