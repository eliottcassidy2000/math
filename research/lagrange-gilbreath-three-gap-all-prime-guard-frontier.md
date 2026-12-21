# Arbitrary-prime guard frontier for the three-gap span 129

**FINITE-EXACT.** Extend [Weil's ranked 3, 5, 7 bank](https://github.com/eliottcassidy2000/math/blob/a241a000e918b0e67c21a39ab70c14e59e5434a3/research/weil-gilbreath-three-gap-exact-span-and-two-guard-frontier.md) at the consecutive-prime prefix ending at 20,831,299. The third endpoint is fixed at 20,831,557. A guard names one interior rank and one prime, and excludes hypothetical tapes for which that endpoint is divisible by that prime. The scope is the same literal truncated-edge folding, with a minimum allowed width of 161. No extra independent cap on any of the three gaps is used.

For guard budgets 0 through 16, the exact least widths are
```
236 226 218 203 199 181 180 178 178 174 173 171 170 168 163 162 161
```

The broader choice of primes gives nothing at one or two checks, but at three checks it drops the width from 218 to 203. An optimal three-check bank is in the replay. At width 161, a bank of size 16 exists, and a separate packing of 16 exact tapes with pairwise disjoint ranked prime-divisibility masks gives the lower bound. The replay prints this packing. The only triple with both interior endpoints prime is (12,105,12); it already passes at 161.

## Method

For each integer point of the pinned endpoint simplex, compute the last failing old-edge width above or at 161 by recording the three terminals at every cut. The inherited binary cutoff makes passing monotone, and the replay verifies that all candidate tapes pass by width 244. Associate to the tape its full set of prime divisors, tagged by endpoint rank. No prime outside these masks can help. At proposed width W, discard successful tapes and find an exact transversal of the remaining masks. A superset of another mask can be discarded. After transposing, a guard whose hit set is contained in another guard's hit set may be discarded for the purpose of the optimum size (not for counting optimal banks). The remaining mask search branches on all guards for one unhit row, using exact integer bitsets. This is the arithmetic tensor calculation in endpoint coordinates: prime tests factor by rank, but cooling selects a coupled family of rows. It is not a global prime gap bound.

## JavaScript replay

```js
const p=20831299,seq=[];
for(let x=p-7000;x<=p+270;x++){
 if(x%2===0)continue;
 let prime=true;for(let d=3;d*d<=x;d+=2)if(x%d===0){prime=false;break;}
 if(prime)seq.push(x);
}
const j=seq.indexOf(p),e=[];
for(let i=1;i<=j;i++){
 let h=(seq[i]-seq[i-1])/2;
 for(let k=0;k<e.length;k++){const v=e[k];e[k]=h;h=Math.abs(v-h);}
 e.push(h);
}
const check=(e,w,S,box)=>{
 const U=box??[S-2,S-2,S-2],y=new Int16Array(w+1),z=new Int16Array(w+2);
 for(let a=1;a<=U[0];a++){
  y[0]=a;for(let i=0;i<w;i++)y[i+1]=Math.abs(y[i]-e[i]);
  if(y[w]>1)return {a,b:1,c:1,layer:1};
  for(let b=1;b<=(box?U[1]:S-a-1);b++){
   z[0]=b;for(let i=0;i<=w;i++)z[i+1]=Math.abs(z[i]-y[i]);
   if(z[w+1]>1)return {a,b,c:1,layer:2};
   let l=1,r=box?U[2]:S-a-b;
   for(let i=0;i<=w+1;i++){const v=z[i],m=Math.max(0,l-v,v-r);r=Math.max(Math.abs(v-l),Math.abs(v-r));l=m;}
   if(r>1){const max=box?U[2]:S-a-b;
     for(let c=1;c<=max;c++){let h=c;for(const v of z)h=Math.abs(v-h);if(h>1)return {a,b,c,layer:3,height:h};}
     throw Error("Interval not exact");
   }
  }
 }
 return null;
};
function find(S,b){
 let l=161,r=e.length;if(check(e,r,S,b))throw Error("upper bracket");
 while(l<r){const m=(l+r)>>1;if(check(e,m,S,b))l=m+1;else r=m;}
 return [l,check(e,l-1,S,b)];
}

if(e.length<244)throw Error('insufficient cutoff'); e.length=244;
let B=[];const S=(seq[j+3]-p)/2,qs=[];
function factor(n){let out=[];for(let q=3;q*q<=n;q+=2)if(n%q===0){out.push(q);while(n%q===0)n/=q;}if(n>1)out.push(n);return out;}
let F=Array.from({length:S},(_,i)=>factor(p+2*i));let prime=F.map((f,i)=>f[0]===p+2*i);
for(let x=1;x<S-1;x++){
 let y=[x];for(const d of e)y.push(Math.abs(y.at(-1)-d));
 for(let b=1;b<S-x;b++){
  const z=[b];for(const d of y)z.push(Math.abs(z.at(-1)-d));
  let c=S-x-b,f=[c];for(const d of z)f.push(Math.abs(f.at(-1)-d));
  let w=161;for(let i=161;i<=e.length;i++)if(Math.max(y[i],z[i+1],f[i+2])>1)w=i+1;
  const guards=[...F[x].filter(q=>q!==p+2*x).map(q=>"1:"+q),...F[x+b].filter(q=>q!==p+2*(x+b)).map(q=>"2:"+q)];
  B.push({x,b,c,w,guards});
 }
}

function minBank(width){
 let rows=B.filter(t=>t.w>width).map(t=>t.guards);
 rows.sort((a,b)=>a.length-b.length);
 let small=[];for(const r of rows)if(!small.some(s=>s.every(g=>r.includes(g))))small.push(r);
 let cols=[...new Set(small.flat())].map(g=>[g,small.reduce((m,r,i)=>r.includes(g)?m|(1n<<BigInt(i)):m,0n)]);
 cols=cols.filter(([g,a],i)=>!cols.some(([h,b],j)=>i!==j&&(a&b)===a&&(a!==b||j<i)));
 const M=(1n<<BigInt(small.length))-1n, by=small.map((_,i)=>cols.filter(([,v])=>v&(1n<<BigInt(i))));
 const mem=new Map([[0n,[]]]);
 function f(m){
  if(mem.has(m))return mem.get(m);
  let k=0;while(!(m&(1n<<BigInt(k))))k++;
  let best=null;for(let [g,b] of by[k]){let r=f(m&~b);if(r&&(!best||r.length+1<best.length))best=[g,...r];}
  mem.set(m,best);return best;
 }
 let a=f(M);
 return {width,raw:rows.length,small:small.length,columns:cols.length,a,states:mem.size};
}

const A=Array.from({length:76},(_,i)=>minBank(161+i));
const best=Array.from({length:17},(_,k)=>A.find(t=>t.a.length<=k).width);
const pack=[],used=new Set();
for(const t of B.filter(t=>t.w>161).sort((a,b)=>a.guards.length-b.guards.length)){
 if(t.guards.some(g=>used.has(g)))continue;
 pack.push(t);for(const g of t.guards)used.add(g);
}
const actual=B.filter(t=>!t.guards.length);
if(S!==129||actual.length!==1||actual[0].w!==161||[actual[0].x,actual[0].b,actual[0].c].join()!=="12,105,12"||pack.length!==16||best.join()!=="236,226,218,203,199,181,180,178,178,174,173,171,170,168,163,162,161")throw Error("certificate");
console.log({best,pack,bankAt203:A[42].a,bankAt161:A[0].a});
```
