function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a}
function factors(n){let s=[];for(let p=2;p*p<=n;p++)if(n%p===0){s.push(p);while(n%p===0)n/=p;}if(n>1)s.push(n);return s}
const mod=(x,n)=>(x%n+n)%n;
const fold=(x,n)=>Math.min(mod(x,n),mod(-x,n));
let scans=0, edges=0, matches=0, maxHull=0;
for(let n=3;n<=1401;n+=2){
 const h=(n-1)/2;
 let ee=0,id=new Set();
 for(let a=0;a<h;a++)if(a*(a+1)%n===0){if(a)ee++;id.add(a);}
 for(let x=0;x<n;x++)if(x*(x-1)%n===0){
   const a=Math.min(fold(x,n),fold(1-x,n)),b=Math.max(fold(x,n),fold(1-x,n));
   if(b!==a+1||!id.has(a)||mod(1-x,n)===x)throw Error("adjacent/read");
   if(a&&gcd(n,x)*gcd(n,1-x)!==n)throw Error("idempotent/read");
   if(a&&((n-2*a-1)**2<n+1))throw Error("height");
   edges++;
 }
 if(ee!==2**(factors(n).length-1)-1)throw Error("count");
 scans++;
}
for(let s=4;s<=36;s+=2){let n=s*s-1,a=(n-s-1)/2;if(a<1||a*(a+1)%n||n-2*a-1!==s)throw Error("sharp");maxHull++;}
function crt(bits,ps){let n=ps.reduce((x,y)=>x*y,1),e=0;for(let i=0;i<ps.length;i++)if(bits[i]){
 let q=n/ps[i],j=1;while(q*j%ps[i]!==1)j++;e+=q*j;
}return e%n;}
const P=[3,5,7,11,13,17], Q=19, N=P.reduce((x,y)=>x*y,Q), blocks=[[0,1],[2,3],[4,5]];
const boards=blocks.map(b=>{
 const out=[];
 for(let mask=0;mask<2**b.length;mask++){
 let bits=Array(P.length).fill(0);for(let i=0;i<b.length;i++)bits[b[i]]=mask>>i&1;
 const e=crt([...bits,0],[...P,Q]), a=Math.min(fold(e,N),fold(1-e,N));
 const d=[a+1,mod(-a,N)].find(x=>x%Q===0);
 if(d!==e)throw Error("sentinel"); out.push(e);
 }return out;
});
for(let seed=0;seed<250;seed++){
 let S=seed+1723;
 const rnd=(m)=>{S=(Math.imul(S,1664525)+1013904223)>>>0;return S%m;};
 const clauses=Array.from({length:2+rnd(12)},()=>Array.from({length:3},()=>[rnd(6),rnd(2)]));
 const qbf=(depth,bits)=>depth===3?clauses.every(c=>c.some(([i,w])=>bits[i]===w)):
 (depth%2===0?[0,1,2,3].some(v=>qbf(depth+1,[...bits,v&1,v>>1])):[0,1,2,3].every(v=>qbf(depth+1,[...bits,v&1,v>>1])));
 const gateClauses=clauses.filter(c=>!c.some(([i,w])=>c.some(([j,z])=>i===j&&w!==z))).map(c=>{
  let uniq=[...new Map(c).entries()], ps=uniq.map(([i])=>P[i]);return [ps.reduce((x,y)=>x*y,1),crt(uniq.map(([,w])=>1-w),ps)];
 });
 const game=(depth,e)=>depth===3?gateClauses.every(([q,c])=>e%q!==c):
 (depth%2===0?boards[depth].some(v=>game(depth+1,(e+v)%N)):boards[depth].every(v=>game(depth+1,(e+v)%N)));
 if(qbf(0,[])!==game(0,0))throw Error("prefix");
 matches++;
}
console.log({scans,idempotents:edges,sharpHeight:maxHull,alternatingCircuits:matches});
