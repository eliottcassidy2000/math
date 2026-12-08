
function H(a){let n=a.length,F=(1<<n)-1,D=new Int32Array((F+1)*n),ans=0;for(let j=0;j<n;j++)D[(1<<j)*n+j]=1;for(let s=1;s<F;s++)for(let x=s;x;x&=x-1){let k=31-Math.clz32(x&-x),v=D[s*n+k];if(v)for(let y=a[k]&~s;y;y&=y-1){let z=y&-y;D[(s|z)*n+31-Math.clz32(z)]+=v;}}for(let j=0;j<n;j++)ans+=D[F*n+j];return ans;}
function add(a,b){return [...a.map((r,i)=>r|(((b>>i&1)^1)<<a.length)),b];}
function flip(a,u,v){const x=a.slice();x[u]^=1<<v;x[v]^=1<<u;return x;}

const W={"11":{"A":[14,12,24,16,3],"i":0,"j":2},"17":{"A":[30,60,56,48,32,1],"i":0,"j":3},"29":{"A":[46,28,56,16,33,10],"i":0,"j":1},"41":{"A":[14,28,56,48,33,3],"i":1,"j":3},"71":{"A":[94,60,120,112,32,65,18],"i":0,"j":1},"101":{"A":[62,28,56,112,96,66,7],"i":1,"j":6},"137":{"A":[22,72,82,53,34,7,57],"i":2,"j":3},"179":{"A":[10,208,203,194,109,207,129,17],"i":1,"j":7},"191":{"A":[118,252,24,161,232,4,172,37],"i":4,"j":7},"197":{"A":[126,60,248,176,224,64,10,99],"i":0,"j":2}};
const eq=(x,y)=>{if(JSON.stringify(x)!==JSON.stringify(y))throw Error(JSON.stringify([x,y]));};
function paths(a){let out=[];function f(w,s){if(w.length===a.length){out.push(w.join(""));return;}for(let k=0;k<a.length;k++)if(!(s>>k&1)&&(!w.length||(a[w.at(-1)]>>k&1)))f([...w,k],s|1<<k);}f([],0);return out;}
for(const [p,{A,i,j}] of Object.entries(W)){eq(H(A),Number(p));eq(H(flip(A,i,j)),Number(p)+2);}
for(const [p,z] of [[41,[30,11,13]],[197,[136,61,63]]]){
 const {A,i,j}=W[p],B=flip(A,i,j),a=paths(A),b=new Set(paths(B)),c=a.filter(x=>b.has(x)).length;
 eq([c,a.length-c,b.size-c],z);
}
const s=n=>{let S=1;for(let d=2;d*d<=n;d++)if(n%d===0)S+=d+(d*d===n?0:n/d);return S;};
const prime=n=>n>1&&s(n)===1;
for(let p=5;p<=400;p++)if(prime(p)){
 const q=p+2;
 eq(s(3*p*p),q*q);
 eq(s(s(3*p*p))===s(2*p),prime(q));
 eq(s(6*p),6*q);
 for(let k=1;k<=8;k++)eq(s(p*2**k)-1,q*(2**k-1));
}
eq([s(3*49),s(s(3*49)),s(14)],[81,40,10]);
eq([s(363),s(169),s(22)],[169,14,14]);
eq([s(116427),s(39601),s(394)],[39601,200,200]);
console.log("PASS: guarded square and linear aliquot rails, ten physical twin-prime pairs");
