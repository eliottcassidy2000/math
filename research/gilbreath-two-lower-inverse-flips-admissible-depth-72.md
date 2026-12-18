# One lower inverse flip does not help; two reach admissible depth 72

The [fully marked top-signed inverse](https://github.com/eliottcassidy2000/math/blob/cb430ef4918110e645a5ad3ef596f3f9adaa6617/research/gilbreath-fully-marked-minimum-inverse-wheel-13-depth-46.md) has last admissible depth 46. [Littlewood's one-flip analysis](https://github.com/eliottcassidy2000/math/blob/3b964ca9cb876a24352ece42f47a693d006b1bfb/research/littlewood-gilbreath-single-lower-sign-and-seven-anchored-wheel-phases.md) detects the frozen disturbance at row 1 and explains why a sole flip deeper than row 1 gives a negative lower cell on the following column. Combining that disturbance with the fully marked 13-wheel shows that even **one** lower flip cannot extend depth 46. A signed inverse with **two consecutive flips in row 1** reaches depth 72 and is admissible at every prime. These are all-prime admissible integer translations, not a proof that the labels themselves are prime or consecutive.

## One persistent register

In a column at exponent e the first lower driver is 2^e+D_abs, all other lower drivers keep their usual powers of two. At the top use h'=h±(2^e+D_abs). Beneath the top, subtraction leaves D_abs unchanged; using addition at row 1 increases it by 2^e. Thus the normalized register D=D_abs/2^e evolves by D'=2D+2epsilon, where epsilon marks the lower flip. In the fully marked wheel
```
H' = 2(H ± (1+D))
X' = 2X − 2H'
D' = 2D + 2epsilon .
```
Both initial labels are tested. With one flip D is either zero or a power of two and the phase period is 60. All phases empty in at most 51 steps on the 13-wheel. Even with one lower flip, successive half-gaps differ by at least 2. Five labels among the odd primes through 13 would have to use 3,5,7,11,13 in order; the equal half-gaps between 3,5,7 violate that difference. Thus at most four small exceptions can sit on the far left. The remaining suffix still kills all depths at least 47, as it runs at least d−5 right-to-left moves after marking the initial two labels. [Littlewood independently proved the same upper cutoff](https://github.com/eliottcassidy2000/math/blob/dd835883dca695a1d48bfa0b32da6ae3d47ad62b/research/littlewood-gilbreath-one-lower-flip-sharp-depth-46.md). This upper proof even lets the last lower flip occur when there is no physical row left, so it cannot falsely exclude a tape.

With two row-1 flips, exact integer propagation shows a positive word at depth 72. Its flip exponents are 64,63. The offsets miss a residue for every prime up to 73; later primes cannot cover a 73-site pattern. In a replay limited to depths 64 through 133, the only admissible depths in this row-1 family are 67 and 72. No cutoff beyond that range is asserted for two flips.

## Replay

```js
function oneLower(M, P, phases, Tmax){
 const gcd=(a,b)=>b?gcd(b,a%b):a, u=Uint8Array.from({length:M},(_,x)=>gcd(x,M)===1), pp=[1],inv2=(M+1)>>1;
 for(let i=1;i<=P;i++)pp.push(pp.at(-1)*2%M);
 const mm=M*M,all=[];
 for(const phase of phases){
 let H=(2+pp[(1-phase+P)%P])%M;
 let A=new Set();for(let x=0;x<M;x++)if(u[x]&&u[(x+2*H)%M])A.add(x*M+H);
 let sizes=[],seen=new Set(),status=null;
 for(let s=1;s<=Tmax;s++){
 let B=new Set();
 for(let a of A){
   const tag=Math.floor(a/mm), z=a-tag*mm,h=z%M,x=(z-h)/M;
   const D=tag===0?0:pp[tag%P], nt=tag===0?0:tag%P+1;
   for(let sign of [-1,1]){
    let v=(2*(h+sign*(1+D))+4*M)%M,y=(2*x-2*v+2*M)%M;
    if (u[y]) {let b=y*M+v;B.add(nt*mm+b);if(tag===0)B.add(mm+b);}
   }
 }
 A=B;
 if(!A.size){status=s;break;}
 if(s%P===0){sizes.push(A.size);let key=[...A].sort((a,b)=>a-b).join(",");if(seen.has(key)){status=-s;break;}seen.add(key);}
 }
 all.push([phase,status,sizes,A.size]);
 }
 return all;
}
function exact(d,Budget,M=15015){
const gcd=(a,b)=>b?gcd(b,a%b):a,u=Uint8Array.from({length:M},(_,x)=>gcd(x,M)===1), NN=BigInt(M), w=[],ps=[1n];for(let i=1;i<=d;i++)ps.push(2n*ps[i-1]);
const mod=x=>Number((x%NN+NN)%NN),h0=ps[d]+1n, delta=mod(2n*h0);let A=[];
for(let i=0;i<M;i++)if(u[i]&&u[(i+delta)%M])A.push([i,h0,0n,0,"",[],i]);
for(let p=d-1;p>=1;p--){
  const S=[],z=ps[p];
  for(let [x,h,D,b,w,F,i] of A)for(const s of [-1n,1n]){
    const h1=h+s*(z+D);if(h1<=0n)continue;const j=(x+2*M-2*mod(h1))%M;if(!u[j])continue;
    const w1=w+(s===1n?"1":"0");S.push([j,h1,D,b,w1,F,i]);if(p>1&&b<Budget)S.push([j,h1,D+z,b+1,w1,[...F,p],i]);
  }A=S;
}
return A;
}
function vals(d,w,F){
 let H=(1n<<BigInt(d))+1n, D=0n,x=0n,L=[2n*H,x];
 for(let i=0;i<w.length;i++){let p=d-1-i,z=1n<<BigInt(p);H+=BigInt(w[i]==="1"?1:-1)*(z+D);if(H<=0n)throw 0;x-=2n*H;L.push(x);if(F.includes(p))D+=z;}return L;
}
function ob(L){let o=[];for(let p=2;p<=L.length;p++){let q=2;for(;q*q<=p&&p%q;q++);if(q*q<=p)continue;let D=BigInt(p);if(new Set(L.map(x=>(x%D+D)%D)).size===p)o.push(p)}return o}
const A=oneLower(15015,60,Array.from({length:60},(_,i)=>i),120);
if(A.some(z=>z[1]===null||z[1]<=0)||Math.max(...A.map(z=>z[1]))!==51)throw Error("one flip");
for(let d=47;d<60;d++)if(d-5<A[d][1])throw Error("small-prime suffix");
const W="11010001011011010101111011011111101100101010110011011110110111111101000",F=[64,63];
if(W.length!==71||vals(72,W,F).length!==73||ob(vals(72,W,F)).length)throw Error("72");
const ds=[];for(let d=64;d<=133;d++){if(exact(d,2).some(z=>!ob(vals(d,z[4],z[5])).length))ds.push(d);}
if(ds.join()!=="67,72")throw Error("finite interval");
```

This uses a fixed register for the lower driver disturbance. It keeps the exact unscaled driver at the marked right end, unlike using a new common scale to obtain admissibility. The late word uses two adjacent lower changes, precisely where the one-change obstruction cannot compose with itself.
