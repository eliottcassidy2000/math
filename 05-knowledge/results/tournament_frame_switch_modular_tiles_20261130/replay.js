const assert=require('node:assert/strict');
function perms(a){const L=[];function v(k){if(k===a.length){L.push(a.slice());return;}for(let j=k;j<a.length;j++){[a[k],a[j]]=[a[j],a[k]];v(k+1);[a[k],a[j]]=[a[j],a[k]];}}v(0);return L;}
const E=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat();
const R=Array.from({length:8},(_,n)=>perms(Array.from({length:n},(_,i)=>i)));
function rows(n,k){const a=new Array(n).fill(0);E(n).forEach(([i,j],e)=>{if(k>>e&1)a[i]|=1<<j;else a[j]|=1<<i;});return a;}
function sig(a,w){let k=0;for(let i=1;i<w.length;i++)if(!(a[w[i-1]]>>w[i]&1))k|=1<<(i-1);return k;}
function obs(a){let n=a.length,hist=new Array(1<<(n-1)).fill(0),aut=0;
 for(const w of R[n]){hist[sig(a,w)]++;if(E(n).every(([i,j])=>(a[i]>>j&1)===(a[w[i]]>>w[j]&1)))aut++;}
 const out=a.map(r=>r.toString(2).split('1').length-1);
 return {H:hist[0],aut,t:hist[0]/aut,star:n%2===1?out.filter(x=>x===(n-1)/2).length*([1,1,2,6,24][(n-1)/2]**2)/aut:0,hist};}
const blocks=(...B)=>{const a=[];let i=0;const N=B.flat().length;for(const b of B){for(let x of b)a.push((x<<i)|(((1<<N)-1)^((1<<(i+b.length))-1)));i+=b.length;}return a;};
const C=[2,4,1], A=blocks(C,[0],[0]), Z=blocks([0],C,[0]);
let x=obs(A),y=obs(Z);
assert.equal(JSON.stringify(x.hist),JSON.stringify(y.hist));assert.equal(x.star,0);assert.equal(y.star,4);
console.log('identical complete signature rings, different star fibres',A,Z,x,y.star);
const seen=new Map();
for(let k=0;k<1024;k++){const a=rows(5,k),x=obs(a),p=x.H+'/'+x.t;if(!seen.has(p))seen.set(p,a);}
console.log('order-five (H,fibre) joint support',Object.fromEntries(seen));
const paley=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>[1,2,4].includes((j-i+7)%7)?1<<j:0).reduce((a,b)=>a|b,0));
assert.equal(obs(paley).H,189);assert.equal(obs(paley).t,9);
let rigid9=obs(rows(5,0));for(let k=0;k<1024;k++)if(obs(rows(5,k)).H===9){rigid9=obs(blocks(rows(5,k),[0],[0]));break;}
assert.equal(rigid9.t,9);assert.equal(rigid9.H,9);
for(let n=2;n<=6;n++){
 const TT=R[n].reduce((h,w)=>{let m=0;for(let i=1;i<n;i++)if(w[i-1]>w[i])m|=1<<(i-1);h[m]^=1;return h;},new Array(1<<(n-1)).fill(0));
 for(let k=0;k<2**E(n).length;k++){let a=rows(n,k), r=TT.map(()=>0);for(let w of R[n])r[sig(a,w)]^=1;assert.equal(r.join(''),TT.join(''));}
 console.log('parity masks at n='+n, TT.flatMap((x,k)=>x?[k]:[]).join(','));
}

function closed4(a){
 const n=a.length;return R[n].filter(w=>[0,1,2,3].every(i=>a[w[i]]>>w[(i+1)%4]&1)&& (n===5||a[w[4]]>>w[5]&1)).length/obs(a).aut;}
for(const [a,b,u,v] of [[[16,1,3,7,14],[20,1,2,7,14],12,8],[[52,17,2,7,12,30],[34,20,1,7,13,30],24,28]]){
 assert.equal(obs(a).hist.join(),obs(b).hist.join());assert.equal(obs(a).aut,1);assert.equal(obs(b).aut,1);
 assert.equal(closed4(a),u);assert.equal(closed4(b),v);console.log('even cycle separates',obs(a).H,u,v);
}
const norm=(x,n)=>(x%n+n)%n;
for(let n=3;n<=31;n+=2){
 const slots=new Set(),table=new Map(),i2=(n+1)/2;const p=E(n);
 for(let [x,y] of p){const m=norm(i2*(x+y),n),z=norm(i2*(x-y),n),d=Math.min(z,n-z);
   slots.add(m+'/'+d);let k=m+'/'+norm(x*y,n);table.set(k,(table.get(k)||0)+1);}
 assert.equal(slots.size,p.length);
 if(n===11)assert.equal(table.size,p.length);
 if(n===15)assert(table.size<p.length);
}
function blue(n,F){
 let p=E(n),free=p.filter(([x,y])=>!F.some(([a,b])=>(x===a&&y===b)||(y===a&&x===b)));
 let r=x=>norm(-x,n), count=0;
 for(let k=0;k<2**free.length;k++){let a=new Array(n).fill(0);
 F.forEach(([x,y])=>a[x]|=1<<y);
 free.forEach(([x,y],i)=>{if(k>>i&1)a[x]|=1<<y;else a[y]|=1<<x;});
 if(p.every(([x,y])=>(a[x]>>y&1)===(a[r(y)]>>r(x)&1)))count++;}
 return count;
}
assert.equal(blue(5,[[0,1],[1,4],[4,0],[2,3]]),8);
assert.equal(blue(5,[[0,1],[0,2],[3,0],[4,0]]),16);
console.log('5-site reflection fixed boards: triangle+arc 8, star 16; modular tile codec exact through 31.');
