const assert=require('node:assert/strict');
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function matching(s){
 if(!s)return [[]];
 const a=s&-s,out=[];
 for(let s2=s^a;s2;s2&=s2-1){const b=s2&-s2;
  for(const m of matching(s^a^b))out.push([a|b,...m]);}
 return out;
}
const panels=matching(255),ch=new Map(),deg=new Map(),edge=new Set();
function code(arr){return arr.sort((a,b)=>a-b).join('/');}
for(const M of panels){
 const even=[];
 for(let b=0;b<16;b++)if(pop(b)%2===0){let x=0;for(let i=0;i<4;i++)if(b>>i&1)x^=M[i];even.push(x);}
 const P=M.map(m=>m&-m), x=P.reduce((a,b)=>a^b,0), W=[x,x^P[0]^ (M[0]^P[0])], cs=[];
 for(let j=0;j<2;j++){
  const N=even.concat(even.map(z=>z^W[j]));cs.push(code(N));
  assert.equal(new Set(N).size,16);assert.equal(N.filter(x=>pop(x)===4).length,14);
  for(let u of N)for(let v of N)assert.equal(pop(u&v)%2,0);
  deg.set(cs[j],(deg.get(cs[j])||0)+1);
 }
 assert(cs[0]!==cs[1]);edge.add(cs.slice().sort().join(':'));
}
assert.equal(panels.length,105);assert.equal(edge.size,105);assert.equal(deg.size,30);
for(let d of deg.values())assert.equal(d,7);
let adj=new Map([...deg.keys()].map(k=>[k,[]]));
for(let s of edge){let [a,b]=s.split(':');adj.get(a).push(b);adj.get(b).push(a);}
const side=new Map(), seed=adj.keys().next().value;side.set(seed,0);
for(let [a,p] of side)for(let b of adj.get(a)){if(side.has(b))assert.equal(side.get(b),1-p);else side.set(b,1-p);}
assert.equal(side.size,30);assert.equal([...side.values()].filter(x=>x===0).length,15);
for(let i of [0,1]){
 let T=[...side.keys()].filter(k=>side.get(k)===i);
 for(let a of T)for(let b of T)if(a!==b)assert.equal(adj.get(a).filter(k=>adj.get(b).includes(k)).length,3);
}
const B=12;
let mu=Array(B+1).fill(0n);mu[1]=1n;
for(let k=1;k<=B;k++)for(let c=0;c<24;c++)for(let j=B;j>=k;j--)mu[j]-=mu[j-k];
const alt=Array(8*B+1).fill(0n);
for(let k=-20;k<=20;k++){let f=(2*k+1)**2;if(f<=8*B)alt[f]+=BigInt(2*k+1)*(k%2===0?1n:-1n);}
let C=Array(8*B+1).fill(0n);C[0]=1n;
for(let i=0;i<8;i++){let D=C.map(()=>0n);for(let j=0;j<=8*B;j++)for(let k=0;k+j<=8*B;k++)if(alt[k])D[k+j]+=C[j]*alt[k];C=D;}
for(let n=1;n<=B;n++)assert.equal(C[8*n],256n*mu[n]);
const t105=252n*4830n*(-16744n),t210=-24n*t105;
function gcd(x,y){return y===0n?x:gcd(y,x%y);}
function red(x,y){let g=gcd(x<0n?-x:x,y);return [String(x/g),String(y/g)];}
const s105=(1n+27n)*(1n+125n)*(1n+343n);
console.log("105 panels; 210 incidences; 30 codes in 15+15; each degree 7; same-side common degree 3.");
console.log("Jacobi derivative difference checked through norm 12.");
console.log("tau(105), tau(210)",String(t105),String(t210));
console.log("variance corrections",red(3n*t105,20n*105n**4n*s105),red(3n*t210,20n*210n**4n*s105*9n));
