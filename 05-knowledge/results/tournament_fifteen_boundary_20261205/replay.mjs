import assert from 'node:assert/strict';
const V=[0,1,2,3,4,5], E=V.flatMap(i=>V.filter(j=>j>i).map(j=>[i,j]));
const primes=[7,2,19,251,839,5,89,13,419,59,83,5669,139,41,29];
const pop=n=>{let r=0;for(;n;n&=n-1)r++;return r;};
const a=[0,1,2,4,8,15], lab=E.map(([i,j])=>a[i]^a[j]);
function sqclass(n){let y=0;for(let [i,p] of [2,3,5,7].entries()){let e=0;while(n%p===0){e^=1;n/=p;}y|=e<<i;}let r=Math.floor(Math.sqrt(n));assert.equal(r*r,n);return y;}
assert.equal(new Set(lab).size,15);
assert.deepEqual(primes.map(p=>sqclass(p+1)),lab);
function scan(x){
 let deg=0,adj=Array(6).fill(0),path=true,sc=0;
 for(const [i,[u,v]] of E.entries())if(x>>i&1){
   deg^=1<<u|1<<v;sc^=lab[i];adj[v]|=1<<u;if(v===u+1)path=false;
 }else adj[u]|=1<<v;
 assert.equal(sc===0,deg===0||deg===63);
 return {path,deg,adj,balanced:sc===0};
}
function h(A){let form=new Int32Array(64*6);for(let i=0;i<6;i++)form[(1<<i)*6+i]=1;for(let s=1;s<63;s++)for(let j=0;j<6;j++)if(form[s*6+j])for(let k=0;k<6;k++)if(!(s>>k&1)&&(A[j]>>k&1))form[(s|1<<k)*6+k]+=form[s*6+j];return form.slice(63*6).reduce((x,y)=>x+y);}
const all=new Map(), chart=new Map();
for(let x=0;x<32768;x++){let {path,adj,balanced}=scan(x);if(!balanced)continue;let H=h(adj);all.set(x,H);if(path)chart.set(x,H);}
assert.equal(all.size,2048);assert.equal(chart.size,64);
let links=[];for(let [u,x] of chart)for(let [v,y] of chart)if(x===23&&y===25&&pop(u^v)<=3)links.push([u,v,scan(u^v).deg]);
assert.equal(links.length,8);assert(links.every(r=>r[2]===63));assert(links.some(r=>r[0]===270&&r[1]===1374));
const factors=m=>primes.filter((p,i)=>m>>i&1), sigma=m=>factors(m).reduce((a,p)=>a*BigInt(p+1),1n);
const a0=270,b0=1374,diff=a0^b0;assert.equal(a0&diff,0);
assert.equal(sigma(a0),2520n**2n);assert.equal(sigma(diff),2520n**2n);assert.equal(sigma(b0),2520n**4n);
const s=a;let inter=new Set();for(let i=1;i<=15;i++)inter.add(s.filter(v=>s.includes(v^i)).length);
assert.deepEqual([...inter],[2]);
const q=v=>+(v!==0&&!s.includes(v));
const pol=(v,w)=>q(v)^q(w)^q(v^w);
function type(e){let z={};for(let x=1;x<=15;x++)if(x!==e&&x<(x^e)){let y=x^e,k=[q(x),q(y)].sort().join('');z[k]=(z[k]||0)+1;assert.equal(pol(e,x),pol(e,y))}return z;}
assert.deepEqual(type(1),{'11':3,'01':4});assert.deepEqual(type(3),{'11':3,'01':3,'00':1});
console.log('Verified the fifteen-prime labels, 64 path charts, 8 minimum 23-to-25 switches, 2520 squares, difference set, and both deletion types.');
