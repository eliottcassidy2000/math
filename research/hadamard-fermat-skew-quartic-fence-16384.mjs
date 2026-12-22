// Exact finite certificate for the skew-quartic coefficient interval [1027,16384].
const gcd=(a,b)=>b?gcd(b,a%b):a,mod=(a,p)=>(a%p+p)%p,K=65520,S=13;
const prime=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true};
function powerRow(p){let a=[],v=1;do{a.push(v);v=v*2%p}while(v!==1);return a}
function bank(){let a=[];for(let p=3;p<=5000;p+=2)if(prime(p)){let pow=powerRow(p);if(K%pow.length===0)a.push({p,pow,map:new Map(pow.map((v,k)=>[v,k]))})}return a}
function orbit(I,x,y,p){let a=x%p,c=y%p,out=[];do{out.push([a,c]);[a,c]=[c,mod(I*c-a-1,p)]}while(a!==x%p||c!==y%p);return out}
function goodPowers(seed,J,j,side,p,pow,map){let R=orbit(seed.I,seed.x,seed.y,p),g=gcd(J,R.length),good=new Uint8Array(pow.length);for(let z=j%g;z<R.length;z+=g){let [a,c]=R[z],d=side?R[(z+R.length-1)%R.length][0]:c;if((1+64*a*d)%p!==0&&map.has(a))good[map.get(a)]=1}return good}
const ps=bank();if(ps.length!==59)throw Error('bank');
let seeds=[],neg=[],extras={1954:7681,4234:5119,6298:6143,8194:6143,11938:12289};
for(let b=1027;b<=16384;b+=3)for(let h=1;h<=(b-3)/64;h++){let I=b-64*h;for(let y=1;(I-2)*y*y-2*y<=h;y++){let D=(I*y-1)**2-4*(y*y+y+h),r=Math.sqrt(D);if(Number.isInteger(r)&&Number.isInteger((I*y-1-r)/2)&&(I*y-1-r)/2>=y)seeds.push({b,I,h,x:(I*y-1-r)/2,y})}}
for(let seed of seeds){let O=orbit(seed.I,seed.x,seed.y,2**S),J=O.length;for(let j=0;j<J;j++)if(O[j][0]===0)for(let side of [0,1]){let L=Array.from({length:K},(_,i)=>i);for(let {p,pow,map} of ps){let good=goodPowers(seed,J,j,side,p,pow,map);L=L.filter(k=>good[k%pow.length]);if(!L.length)break}if(L.length){let p=extras[seed.b];if(!prime(p))throw Error('unknown extra');let pow=powerRow(p),map=new Map(pow.map((v,k)=>[v,k])),good=goodPowers(seed,J,j,side,p,pow,map),g=gcd(K,pow.length);
if(L.some(k=>good.some((v,i)=>v&&i%g===k%g)))throw Error('nonempty extra');
neg.push({b:seed.b,J,j,side,L,p})
}}}
if(seeds.length!==660||new Set(seeds.map(x=>x.b)).size!==639||neg.length!==9)throw Error('negative census');
console.log({negativeSeeds:seeds.length,negativeCoefficients:new Set(seeds.map(x=>x.b)).size,extra:neg});
let posBad=[];for(let b=1027;b<=16384;b+=3){if(!(b%2))continue;let sides=[null,null];for(let {p,pow} of ps){let good=[new Uint8Array(p),new Uint8Array(p)];for(let s=0;s<p;s++){let I=(b+64*s*(s+1))%p,x=mod(I*s-1,p),y=mod(I*x-s-1,p);if((1+64*x*s)%p!==0)good[0][x]=1;if((1+64*x*y)%p!==0)good[1][x]=1}for(let t=0;t<2;t++){if(sides[t]===null){sides[t]=[];for(let k=0;k<K;k++)if(good[t][pow[k%pow.length]])sides[t].push(k)}else sides[t]=sides[t].filter(k=>good[t][pow[k%pow.length]])}if(!sides[0].length&&!sides[1].length)break}if(sides[0].length||sides[1].length)posBad.push({b,phases:sides})}
if(JSON.stringify(posBad.map(o=>o.b))!==JSON.stringify([1921,2047,5431,6487,8065,8191]))throw Error('positive census');console.log({posBad});
function fpow(a,n,p){a=mod(a,p);n=mod(n,p-1);let r=1;while(n){if(n&1)r=r*a%p;a=a*a%p;n>>=1}return r}
function unitLock(b,k0,j0){
const p=3,theta=[0,1,0];function mul(a,c){let v=Array(5).fill(0);for(let i=0;i<3;i++)for(let j=0;j<3;j++)v[i+j]+=a[i]*c[j];for(let i=4;i>=3;i--){v[i-3]+=8*v[i];v[i-2]-=b*v[i];v[i-1]-=8*v[i]}return v.slice(0,3).map(x=>mod(x,p))}
function pow(a,n){n=mod(n,26);let r=[1,0,0];while(n){if(n&1)r=mul(r,a);a=mul(a,a);n>>=1}return r}
const U=mul(pow([2,2,0],3),pow(theta,-(k0+3))),key=a=>a.join(',');
if(key(pow(U,2))==='1,0,0'||key(pow(U,26))!=='1,0,0')throw Error('order');
let ss=[];for(let s=0;s<3;s++)if(mod(64*s**3+64*s*s+b*s-1,3)===fpow(2,k0,3)){let eta=mul(pow([8*s%3,2,0],3),pow(theta,-(k0+3)));ss.push([s,Array.from({length:13},(_,j)=>j).find(j=>key(pow(U,2*j))===key(pow(eta,2)))])}
const q=521,roots=[];for(let r=0;r<q;r++)if(mod(r**3+8*r*r+b*r-8,q)===0)roots.push(r);
if(!prime(q)||roots.length!==3||K%(q-1))throw Error('split');
let m=(q-1)/13,proj=roots.map(r=>fpow(fpow(8-r,3,q)*fpow(r,-(k0+3),q)%q,m,q)),poss=[];
for(let s=0;s<q;s++)if(mod(64*s**3+64*s*s+b*s-1,q)===fpow(2,k0,q)){
let eta=roots.map(r=>fpow(fpow(8*s-r,3,q)*fpow(r,-(k0+3),q)%q,m,q));for(let [u,j] of ss)if(eta.every((v,i)=>v===fpow(proj[i],j,q)))poss.push([u,s,j])}
if(JSON.stringify(poss)!=='[[1,1,1]]'||ss.find(([s])=>s===0)[1]!==j0)throw Error('unit');
return {b,k0,roots,ss,poss}
}
console.log({unitLocks:[unitLock(1921,11,7),unitLock(8065,13,0)]});
function biggcd(a,b){while(b)[a,b]=[b,a%b];return a};function pw(a,n,m){let r=1n;while(n){if(n&1n)r=r*a%m;a=a*a%m;n>>=1n}return r}
let hits=[];for(let b=1027;b<=16384;b+=3)for(let n=2;n<=16;n++){let T=1n<<BigInt(n-1),D=T**4n+8n*T**3n+BigInt(b)*T*T-8n*T+1n,g=biggcd(D,(pw(2n,1n<<BigInt(n),D)+1n)%D);if(g>1n)hits.push({b,n,g:g.toString()})}
if(hits.length!==329||new Set(hits.map(o=>o.b)).size!==327||hits.some(o=>o.n>5)||hits.some(o=>[5431,6487].includes(o.b)))throw Error('early');
console.log({earlyByRung:hits.reduce((a,o)=>(a[o.n]=(a[o.n]||0)+1,a),{}),earlyCoefficients:327,unresolved:[5431,6487]});