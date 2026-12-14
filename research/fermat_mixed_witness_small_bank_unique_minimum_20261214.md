# The optimal mixed-bank witness is unique among all one-lift choices

To prove a fixed-bank lower bound for the 16-class Fermat quotient, one may pick **any** one small-prime lift for each of the 64 large-prime phase rows. Each row's small-prime lift must agree with its large-prime row modulo four. The [mixed physical bound](https://github.com/eliottcassidy2000/math/commit/fef96827f3facc4ea75b29e5cb03d854998348b2) used the constant-by-residue assignment (440,145,406,255) and the small retained bank contributed 5,040 useful pair cuts. This is the **unique global minimum** over all such 64-row lifts, even if one allows a different tuple in every quotient class. The new statement optimizes the retained debit, not the entire mixed cut certificate.

## A polarization identity reduces 315^64 choices to 315^4

In one retained small-prime column let h_i be the number of ones among the four lifts in quotient class i. The cut cost between classes i and j is
```
4(h_i+h_j)−2h_i h_j
  = h_i(4−h_i)+h_j(4−h_j)+(h_i−h_j)².
```
Summing over the class pairs and all retained small-prime columns gives exactly
```
15 Σ_i E_i + Σ_(i<j) ||h_i−h_j||²,
```
where E_i is the sum of the six distances between the four selected words in class i, and h_i is now its population vector. Every class has exactly the same choice of four residue-compatible words. The exact four-way minimum is E_i=21, and the tuple shown above is its only attainer. Repeating that tuple nulls the nonnegative square term; hence the global minimum is 15·16·21=5,040 and uniquely attained. With weighted class-pair cuts, replace 15 by the weighted degree of each class and weight the corresponding squared term; the same unique minimizer works for positive cyclic class-distance weights.

The replay computes all six 315×315 pair-distance tables. When fixing the first two lifts, bound the remaining two using independently best distances to both fixed lifts and the global minimum distance between their residue classes. If that bound is still at most 21, check the remaining possibilities using the final lower bound for the last lift. There are 79,976 initial pairs past the weaker global-min test, only 50 surviving triples, and precisely one actual minimizer.

At the minimum-debit witness, each of the unused small columns reads the same four-bit pattern in every large quotient class. There are exactly **966** unused small slots spending the maximum 960 cross-class cuts; another 1,234 spend 720 and 300 spend zero. This follows from scanning 2,521 slots and excluding the 21 retained. The stronger [large-slot endpoint](https://github.com/eliottcassidy2000/math/commit/5e8a5952f4f53e0a2a94cacc4b368a20da69acf2) uses specific critical pairs, not just this aggregate debit.

```js


function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}


const w=words(2521,1260,1260,A), n=315;
const D=Array.from({length:4},()=>Array(4).fill(null)), mi=Array.from({length:4},()=>Array(4).fill(0));
for(let r=0;r<4;r++)for(let t=r+1;t<4;t++){
 let m=99;const d=new Uint8Array(n*n);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){let v=pop(w[4*i+r]^w[4*j+t]);d[n*i+j]=v;m=Math.min(m,v);}
 D[r][t]=d;mi[r][t]=m;
}
let best=21,W=[440,145,406,255],nAB=0,nC=0,nW=0;
let tally=new Uint32Array(100);
const a=D[0][1],b=D[0][2],c=D[0][3],d=D[1][2],e=D[1][3],f=D[2][3];
for(let i=0;i<n;i++)for(let j=0;j<n;j++){
 const z=a[n*i+j];
 if(z+mi[0][2]+mi[0][3]+mi[1][2]+mi[1][3]+mi[2][3]>best)continue;
 nAB++;
 let wb=99,wc=99;
 for(let h=0;h<n;h++){wb=Math.min(wb,b[n*i+h]+d[n*j+h]);wc=Math.min(wc,c[n*i+h]+e[n*j+h]);}
 if(z+wb+wc+mi[2][3]>best)continue;
 for(let k=0;k<n;k++){
  const u=z+b[n*i+k]+d[n*j+k];
  if(u+wc+mi[2][3]>best)continue;
  nC++;
  for(let l=0;l<n;l++){
   const v=u+c[n*i+l]+e[n*j+l]+f[n*k+l];
   if(v<=best){
    if(v<best){best=v;W=[4*i,4*j+1,4*k+2,4*l+3];nW=0;}
    nW++;
   }
  }
 }
}

if(best!==21||W.join()!=="440,145,406,255"||nW!==1||nAB!==79976||nC!==50)throw Error("tuple census");
const h=new Uint32Array(5),q=2521,Q=new Uint8Array(q);
for(let x=0;x<q;x++)Q[x*x%q]=1;
const V=W.map(i=>bits(q,1260,i+8,Q));
for(let k=0;k<q;k++)if(!A.includes(k)){
 const c=V.reduce((z,v)=>z+(v[k>>5]>>>(k&31)&1),0);
 h[c*(4-c)]++;
}
if([...h].join()!=="300,0,0,1234,966")throw Error("small histogram");
console.log({best,W,nW,nAB,nC,small:[...h]});
```
