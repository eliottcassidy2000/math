# Both ragged boundaries push the 737-driver fence to depth 8,517,430

**Rooted at the actual primes.** The true prefix through **151,420,231** forces at least **737 odd half-gap right-edge entries at depths ≥8,517,430**, for every continuation by positive integral half-gaps. This is 309 depths beyond the [one-fragment bound at 8,517,121](https://github.com/eliottcassidy2000/math/blob/a8204cd9a5c1770e52eabe85fc52e635aee04a6a/research/gilbreath-prime2-sparse-ragged-tail-cutoff-8517121.md) on the identical prime anchor. Every earlier driver of height at most 738 has enough deeper mass to pass the no-hole gate. Neither the next actual gap nor taller or later drivers are bounded by this computation.

## The weighted two-fragment check

Take the original 8,519,679 half-gap parity bits, apply the sparse Pascal difference of order D=8,517,120 and reverse the surviving 2,559 known bits. In the shifted triangle a driver at depth j corresponds to physical depth D+j, because differences compose over F₂. Using lanes of width P=256, charge a coefficient in lane u and high index v exactly when vP+u ≥ t; the requested physical depth is D+t. In particular the first max(0,ceil((t−u)/P)) columns in lane u are free. A shift of the *observation* block does not change these coefficient labels.

For a fixed alignment s and shared high phase h, transform every complete block in its low digit using the subset zeta matrix Z (an involution over F₂). Do the same on the known prefix of the final partial block: a low address u uses only submasks ≤u, so the observed transformed bits there are exact. The initial partial block has a known *suffix*, which cannot be transformed one lane at a time. For each lane, compute two costs for the two possible transformed initial bits, retaining the subsequent complete observations and any available final observation.

For those costs use the high Pascal column dictionary modulo Q=16. All relevant sequences of high addresses use at most 11 observations. They cross at most one Q-boundary. Lucas factors the higher bits into a constant selector on each side of the carry; thus every coefficient gives one of a full, left-masked or right-masked low column (or zero). Distinct identical charged columns can be collapsed: two uses cancel. The real free columns have high indices starting at 0, so add their actual unmasked low columns with cost zero. This is valid even when the observation phase crosses the Q-boundary, since free indices are <Q. Include every permitted column to obtain a lower bound; not every choice of columns in every lane need be physically simultaneously realizable.

To enforce the entire first fragment, zero-fill the unknown prefix and transform this filled block to z₀. A feasible transformed first row is z₀+Zx with x supported in its first P−s entries. Translate the two costs by z₀. Then use [Fermat's weighted suffix recursion](https://github.com/eliottcassidy2000/math/blob/6bf79d0506e8a8086d15c32da1e54e06acf29e72/research/fermat-gilbreath-exact-pascal-suffix-weight-dyadic-recursion.md), as in [Hardy's unweighted two-fragment application](https://github.com/eliottcassidy2000/math/blob/433275722818fe8401e3502b0b984af6db12f1f5/research/hardy-gilbreath-both-ragged-pascal-boundaries.md). In a split into halves the output is (Zx₀,Zx₀+Zx₁). If only x₀ can be nonzero, the two transformed halves agree and their costs add. Otherwise x₀ is unconstrained, and for each bit of Zx₁ minimize over both corresponding choices of Zx₀. This gives the exact minimum for the chosen slice of the relaxed model. Then minimize over s,h. When s=0 no first block is required.

| Physical depth | Minimum charged columns |
|---:|---:|
| 8,517,120 | 836 |
| 8,517,220 | 805 |
| 8,517,320 | 770 |
| 8,517,420 | 741 |
| **8,517,430** | **737** |
| 8,517,431 | 736 |
| 8,517,520 | 714 |

The same minimizing alignment (s,h)=(208,11) witnesses the two adjacent minima; at the 737 cutoff the one-fragment relaxation in that phase gives just 680. This certifies the cutoff for the stated weighted relaxation, not a counterexample deeper on an actual prime edge. [Curried boundaries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) supplied the instruction to store the response at the marked horizon, rather than its unweighted total.

### Archive transfer ledger

- [Pentagonal Witt carries](https://github.com/eliottcassidy2000/math/commit/614f62cc312ae8c0c258292e6e9f8c839e81af98): a carry can vanish on one return chart but not another; keep the exact shared phase instead of pooling charts. No Witt multiplication is used here.
- [Cooperative tournament intervals](https://github.com/eliottcassidy2000/math/commit/c99812bd7a90d3d4d518afb22e2399d077b5bd04): forgetting labels permits gluing only where the exact subset mark survives. The low-address marks govern which suffix coordinates can be joined here; tournament isomorphism is not a certificate.
- [Balanced-split finite-difference inverse](https://github.com/eliottcassidy2000/math/commit/78efc32753df6bbaae9e59285c112e9f785d89f9): split the exact read by finite-difference degree before recovering parity. The matching inverse is rational, while the present inversion is binary and exactly weight-preserving only in the coefficient labels, not on raw observations.

## Replay

```js
const N=8519679,X=151420231,D=8517120,P=512;
const z=new Uint8Array((X>>4)+1),b=new Uint8Array(N),mark=x=>z[x>>4]&(1<<((x>>1)&7));
for(let p=3;p*p<=X;p+=2)if(!mark(p))for(let v=p*p;v<=X;v+=2*p)z[v>>4]|=1<<((v>>1)&7);
let n=0,last=3;
for(let p=5;p<=X&&n<N;p+=2)if(!mark(p)){b[n++]=((p-last)>>1)&1;last=p;}
if(n!==N||last!==X)throw Error("anchor");
const g=new Uint8Array(N-D);
for(let j=D;;j=(j-1)&D){
 for(let i=0;i<g.length;i++)g[g.length-1-i]^=b[i+j];
 if(j===0)break;
}

function solve(E,P,t=0){
let v=g;for(let d=D;d<E;d++){let w=new Uint8Array(v.length-1);for(let i=0;i<w.length;i++)w[i]=v[i]^v[i+1];v=w;}
const m=v.length,Jmax=Math.floor(m/P);
if(Jmax>12 || Jmax<2)return null;
const Q=1<<Math.ceil(Math.log2(Jmax+1)), cache=new Map();
function cost(J,h,k){
 const key=(J*Q+h)*32+k;if(cache.has(key))return cache.get(key);
 const lim=1<<J, left=(1<<Math.min(J,Q-h))-1, right=(lim-1)^left;
 const pats=Array.from({length:Q},(_,a)=>{let z=0;for(let i=0;i<J;i++)if((((h+i)%Q)&a)===a)z|=1<<i;return z;});
 const seen=new Set([...pats,...pats.map(z=>z&left),...pats.map(z=>z&right)]);
 const d=new Uint8Array(lim).fill(100);d[0]=0;
 for(const u of seen)for(let i=0;i<lim;i++)if((i^u)>i){const a=d[i],b=d[i^u];d[i]=Math.min(a,b+1);d[i^u]=Math.min(b,a+1);}
 for(let a=0;a<k;a++){const u=pats[a];for(let i=0;i<lim;i++)if((i^u)>i)d[i]=d[i^u]=Math.min(d[i],d[i^u]);}
 cache.set(key,d);return d;
}
let best=Infinity,barg;
for(let s=0;s<P;s++){
 const J=Math.floor((m-s)/P),rem=(m-s)%P;
 const a=new Uint16Array(P);
 for(let i=0;i<P;i++)for(let j=0;j<=J;j++)a[i]|=(v[s+i+j*P]??0)<<j;
 for(let k=1;k<P;k*=2)for(let i=0;i<P;i++)if(i&k)a[i]^=a[i^k];
 for(let h=0;h<Q;h++){
 let w=0;
 for(let u=0;u<P;u++){const j=J+Number(u<rem),k=Math.max(0,Math.ceil((t-u)/P));w+=cost(j,h,k)[a[u]&((1<<j)-1)];}
 
let exact=w,dh=(h+Q-1)%Q;
if(s>0){
 const y=P-s,dh=(h+Q-1)%Q;
 const a0=new Int16Array(P),a1=new Int16Array(P);
 for(let u=0;u<P;u++){
    const j=J+Number(u<rem),k=Math.max(0,Math.ceil((t-u)/P));
    const z=(a[u]&((1<<j)-1))<<1,d=cost(j+1,dh,k);
    a0[u]=d[z];a1[u]=d[z|1];
 }
 const raw=new Uint8Array(P);for(let i=y;i<P;i++)raw[i]=v[i-y];
 for(let bit=1;bit<P;bit*=2)for(let i=0;i<P;i++)if(i&bit)raw[i]^=raw[i^bit];
 for(let u=0;u<P;u++)if(raw[u]){const w=a0[u];a0[u]=a1[u];a1[u]=w;}
 exact=Math.max(exact, cube(a0,a1,y));
}
if(exact<best){best=exact;barg=[s,h,w];}

 }
}
return [best,barg];
}

function cube(a,b,k){
 const n=a.length;if(!k){let c=0;for(let i=0;i<n;i++)c+=a[i];return c;}
 if(k===n){let c=0;for(let i=0;i<n;i++)c+=Math.min(a[i],b[i]);return c;}
 const h=n>>1, c=new Int16Array(h),d=new Int16Array(h);
 for(let i=0;i<h;i++)if(k<=h){c[i]=a[i]+a[i+h];d[i]=b[i]+b[i+h];}
 else{c[i]=Math.min(a[i]+a[i+h],b[i]+b[i+h]);d[i]=Math.min(a[i]+b[i+h],b[i]+a[i+h]);}
 return cube(c,d,k<=h?k:k-h);
}

const R=[[0,836],[100,805],[200,770],[300,741],[310,737],[311,736],[400,714]];
for(const [cut,want] of R) {
 const B=solve(D,256,cut);
 if(B[0]!==want)throw Error(JSON.stringify({cut,B,want}));
 if((cut===310||cut===311)&&B[1].slice(0,2).join()!=="208,11")throw Error("phase");
}

```
