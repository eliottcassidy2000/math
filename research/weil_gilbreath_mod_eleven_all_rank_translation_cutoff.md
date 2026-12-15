# Exact mod-eleven translation cutoffs at every rank

In the [mod-eleven sharp-tent model](https://github.com/eliottcassidy2000/math/blob/e5273508593739eebf93b11d9ff6cfb1f72694d3/research/gilbreath-mod-eleven-tent-exact-three-scale-slopes.md), keep each admissible positive translation of a signed word as a different packet. At rank K require that the first K packets of the eventual smallest-slope word all strictly precede every other signed word. Write S_K for the least positive scale from which this holds permanently, counting even a tie as failure.

With P=111546435 and G=P/7=15935205, the exact answer is
```
S_1 = 307114861
S_K = 1 + G (6 + 7 floor((175 K - 124)/28)),   K >= 2.
```
The first four cutoffs are 307114861, 987982711, 1657261321 and 2326539931. The progression obeys S_(K+4)=S_K+25P for K>=2. This extends the [rank-one certificate](https://github.com/eliottcassidy2000/math/blob/5ea7b9e830195088334aa3ba51540645b6e904e0/research/gilbreath-mod-eleven-sharp-scale-law-onset.md) but switches its decisive ray: at rank one there are two active wheels, 7 and 11; at every higher rank only wheel 7 is active. Compare the [mod-seven rank formula](https://github.com/eliottcassidy2000/math/blob/06ad50b76e43ab762b56b9a3237ca3b28a34b37e/research/heraclitus_gilbreath_mod_seven_all_rank_translation_cutoff_20261215.md), with period three in rank.

## Proof and finite tests

For an exact divisibility profile f, write s=g t where g=gcd(s,P). Every translation is g u. The normalized half-span is t T + 25u, with T the shape sum. Among the wheels not dividing g, let B be the product of those with a non-full mask for the preferred word, and A the product of their mask sizes. The preferred word's admissible translations repeat in B, with A per period. Full wheels can be dropped for computing its Kth translation u_K, but not from the scale's exact profile or from the rival test. If the next shape sum is higher by d>0, a failure requires
```
d t <= 25(u_K-1),   u_K <= B ceil(K/A).
```
A full enumeration of the 22 sign bits computes d for each profile. A word that covers every residue at an active wheel is impossible; an omitted residue at each active wheel suffices by CRT. The replay reuses the rank-one two-minimum scan and verifies all 256 profiles. The archive's [bound-height capacity](https://github.com/eliottcassidy2000/abstract-structures/commit/0df9d47764157517cee89cdda43310f907087506) suggests measuring available translations before pricing a cutoff; the [dual Newton-wheel card](https://github.com/eliottcassidy2000/abstract-structures/commit/2c7ce2c182b84ba5089fcd8cc1e7d55490a72575) warns that a complete period adds a partial-period correction; and [fixed-vector phase intersections](https://github.com/eliottcassidy2000/abstract-structures/commit/0c52807a99ba323429ce8d41e0a201d5c0560749) motivate keeping a common phase across competing reads, not pairing independent optima.

The fully divisible ray gives the failure scale P floor(25(K-1)/4) for K>=2, at least P(25(K-1)-3)/4. For K>=5 all except two profiles are eliminated by comparing this last affine lower bound with the upper bound g(25/d)[B(K+A-1)/A-1]. Both the value at K=5 and its slope are smaller, as checked exactly by integer cross-multiplication. On the remaining two profiles, which are the fully divisible ray and the 7-only active ray, rivals with d>=5 are eliminated by the same comparison from K=6 (use A=1 and B=1 or 7); at K=5 compare with the exact fully divisible witness 25P. For K=1 through 4, enumerate the finite possible scales above the best of the two dominant-ray witnesses, using the displayed bound, then check every eligible signed word and translation. There are 19, 3, 3, 3 candidates after using u_K exactly. Only rank one improves its dominant-ray witness.

On the 7-only ray, the preferred word 2708826 has normalized translation mask u/t=3 mod 7, and the sole d=4 rival 1223341 has u/t=6 mod 7. For phase r=t mod 7, its last failure is the largest t congruent to r such that
```
4t <= 25 (7(K-1) + (3r mod 7) - (6r mod 7)).
```
Each ray's scale increases by 25P when K increases by four, including the fully divisible ray. Checking K=2,3,4,5 gives r=6 every time. The last failure is strict: equality would require 28 to divide 175K-124, which is already impossible modulo 7. This proves sharpness.

These are wheel-admissible packets, not a prime occurrence or a proof of Gilbreath.

## Exact JavaScript replay

```js
const P=[3,5,7,11,13,17,19,23], W=[3722040,2708826,611675], B=[176,108,100];
const Z=new Int16Array(25), A=new Int16Array(256).fill(30000),
 B2=new Int16Array(256).fill(30000);
const range=n=>Array.from({length:n},(_,i)=>i);
const mode=f=>!(f&1)?0:(f&7)===7?2:1;
function fill(w){
 let x=0,lo=0,total=0; Z[0]=Z[1]=0;
 for(let j=0;j<22;j++){
  x+=(w>>j&1?1:-1)*(j<11?j+1:22-j);
  Z[j+2]=x; lo=Math.min(lo,x); total+=x;
 }
 Z[24]=x;
 for(let i=0;i<25;i++)Z[i]-=lo;
 return total+x-25*lo;
}
function mask(p,first=false){
 let out=0;
 for(let m=0;m<p;m++){
  let x=0,s=1;
  for(const v of Z){x=(x+2*(v+m))%p;s|=1<<x;if(s===(1<<p)-1)break;}
  if(s!==(1<<p)-1){out|=1<<m;if(first)return out;}
 }
 return out;
}
for(let w=0;w<1<<22;w++){
 const T=fill(w); let f=0;
 for(let i=0;i<P.length&&T<=B2[f];i++)if(!mask(P[i],true))f|=1<<i;
 if(T>B2[f])continue;
 for(let g=f;g<256;g=(g+1)|f){
  if(T<A[g]){B2[g]=A[g];A[g]=T;}else if(T<B2[g])B2[g]=T;
 }
}

const LL=W.map(w=>{fill(w);return P.map(p=>[p,range(p).filter(x=>mask(p)>>x&1)]);});
const RR=range(256).map(f=>{
 const q=mode(f);let G=1,B=1,H=1;
 if(A[f]!==[176,108,100][q])throw Error("unexpected minimum");
 LL[q].forEach(([p,m],i)=>{if(f>>i&1)G*=p;else if(m.length<p){B*=p;H*=m.length;}});
 const d=B2[f]-A[f];if(!H||d<=0)throw Error("bad profile");
 return {f,q,G,B,A:H,d};
});
const rows=RR,L=LL,Q=111546435,G=Q/7;
function dom(k){let n=k-1,out=[Q*Math.floor(25*n/4)];for(let r=1;r<=6;r++){const U=Math.floor(25*(7*n+3*r%7-6*r%7)/4);out.push(G*(r+7*Math.floor((U-r)/7)));}return out;}
function eligible(x,t,u){return L[x.q].every(([p,m],i)=>(x.f>>i&1)||m.length===p||m.some(v=>v*t%p===u%p));}
const C=[],O=[];
for(let k=1;k<=4;k++){
 let base=Math.max(0,...dom(k)); 
 for(const x of rows)for(let t=Math.max(1,Math.floor(base/x.G)+1);t*x.d<=25*(x.B*Math.ceil(k/x.A)-1);t++){
  if(L[x.q].some(([p],i)=>!(x.f>>i&1)&&t%p===0))continue;
  let hits=0,u=0;while(hits<k){u++;if(eligible(x,t,u))hits++;}
  const cap=Math.floor(25*(u-1)/t);
  if(cap>=x.d)C.push({k,f:x.f,q:x.q,s:t*x.G,t,u,cap});
 } O.push([k,base,C.filter(c=>c.k===k).length,Math.max(0,...C.filter(c=>c.k===k).map(c=>c.cap))]);
}

for(const x of RR)if(![251,255].includes(x.f)){
 if(100*x.G*(x.B*(x.A+4)-x.A)>=97*Q*x.A*x.d ||
  100*x.G*x.B>=25*Q*x.A*x.d)throw Error("affine exclusion");
}
for(let k=2;k<=5;k++)if(Math.max(...dom(k))!==dom(k)[6])throw Error("r6");
if(String(O.map(r=>r[2]))!=="19,3,3,3")throw Error("prefilter");
const X={251:[],255:[]};for(let w=0;w<1<<22;w++){
 const T=fill(w);
 if(T===112){const m=mask(7);if(m)X[251].push([w,m]);}
 if(T===104)X[255].push(w);
}
if(JSON.stringify(X)!=='{"251":[[1223341,64]],"255":[611674,2708827]}')throw Error("rivals");
for(const c of C)c.hit=[];
for(let w=0;w<1<<22;w++){const T=fill(w);for(const c of C){const d=T-[176,108,100][c.q];if(d<1||d>c.cap)continue;
 const I=range(8).filter(i=>!(c.f>>i&1));const R=I.map(i=>[P[i],mask(P[i])]);if(R.some(([,m])=>!m))continue;
 const ub=c.u-Math.ceil(c.t*d/25);for(let u=1;u<=ub;u++)if(R.every(([p,m])=>range(p).some(j=>(m>>j&1)&&j*c.t%p===u%p))){c.hit.push([w,u,c.u*25-c.t*d-u*25]);break;}
}}
for(let k=1;k<=4;k++){
 const last=Math.max(...C.filter(c=>c.k===k&&c.hit.length).map(c=>c.s),...dom(k));
 if(last!==[307114860,987982710,1657261320,2326539930][k-1])throw Error("cutoff "+k);
}

```
