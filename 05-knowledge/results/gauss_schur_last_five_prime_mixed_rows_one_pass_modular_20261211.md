# Independent one-cap certificates for the last two five-prime Schur charts

Following [the three-support reduction](gauss_schur_five_prime_partner_contrasts_20261211.md), Hadamard closed 2730, and [Riemann closed the two remaining charts by aligned adjacent rows](https://github.com/eliottcassidy2000/math/commit/9e8eaaab33d515caeb41f3fb813a2aeb89446938). The following independent computation instead bounds the **entire free nonzero mixed chart**, with neither signed-moment tests nor separating unit and nonunit readings. Euler independently used a related modular projection with finer caps and explicit zero auditing. Here one fixed cap suffices in each case, and the zero bucket can simply remain in the calculation.

| Retained order B | New prime R | Stable budget BR | Fixed row cap C | Modular lower bound |
|---:|---:|---:|---:|---:|---:|
| 210 | 11 | 2310 | 280 | 2316 |
| 330 | 13 | 4290 | 425 | 4398 |

## The modular projection can only undercharge

In a rescaled mixed chart choose an integer median as origin and let x run over the actual integer sites. This is a free lower bound: choosing the median cannot increase occupation cost, and translating rotates the common reading and permutes row labels. A harmless choice of primitive B-th root absorbs the phase convention, so row x≡r (mod R) has a signed reading Σ ε_x ζ^x, common to all R rows. If the budget BR is respected, at least one row has cost ≤B.

Choose the reported prime p≡1 mod B and a root z of exact order B in F_p. Evaluation ζ↦z is a ring homomorphism Z[ζ]→F_p: at p∤B, an exact-order root is a zero of Φ_B. Thus all rows of a common reading have the same projected value. Different true readings may collide, even with zero; retaining all projected buckets only lowers the minimum. Necessarily the bucket occurs among nonempty subsets of cost ≤B in at least one row. For each such bucket and row, keep the least signed-subset cost ≤C, defaulting to C+1 when absent. The sum is a valid lower bound on every chart selecting the bucket. Every nonempty row under the cap occurs in the enumeration because individual site costs are nonnegative.

The integer implementation accumulates savings C+1−minimum from the default total R(C+1). At B=330 it also uses two exact symmetries to halve the search twice: normalize a reading up to overall sign, and visit one of each pair of opposite residue rows. The reflected row is obtained by evaluating inverse phases on the same support. This visits 83,530,746 capped signed subsets and retains 16,717,767 candidate buckets. The independent lower bounds in the table exceed budget before imposing a single balance constraint. They lift through every prime-power scale by the standard marked divisor argument.

```js
function(M,R,C,log){
 function prime(n){if(n%2===0)return n===2;for(let p=3;p*p<=n;p+=2)if(n%p===0)return false;return true;}
 let mod=Math.floor(2000000000/M)*M+1;while(!prime(mod))mod-=M;
 const b=BigInt(mod);
 const pow=(a,n)=>{let x=1n;a=BigInt(a);for(;n;n>>=1,a=a*a%b)if(n&1)x=x*a%b;return Number(x);};
 const pf=[];for(let p=2;p<=M;p++)if(M%p===0&&prime(p))pf.push(p);
 let root;for(let g=2;;g++){root=pow(g,(mod-1)/M);if(pf.every(p=>pow(root,M/p)!==1))break;}
 const V=Array.from({length:M},(_,i)=>pow(root,i));
 const size=1<<24,mask=size-1,keys=new Uint32Array(size),acc=new Uint16Array(size),seen=new Uint16Array(size),done=new Uint8Array(size);
 let count=0;const find=(x,insert)=>{let j=(Math.imul(x,2654435761)^x>>>17)&mask;while(keys[j]&&keys[j]!==x)j=(j+1)&mask;if(keys[j])return j;if(!insert)return -1;if(++count>size/2)throw Error("table");keys[j]=x;return j;};
 const rows=Array.from({length:R},()=>[]);
 for(let x=-C;x<=C;x++){const j=(x%R+R)%R;rows[j].push([Math.abs(x),V[(x%M+M)%M]]);}
 rows.forEach(X=>X.sort((a,b)=>a[0]-b[0]));
 function walk(X,cap,f){
   function go(i,t,h,depth){
    if(depth)f(h,t);
    for(let k=i;k<X.length;k++){
     const [g,z]=X[k];if(t+g>cap)break;
     const a=h+z,d=h-z;go(k+1,t+g,a>=mod?a-mod:a,depth+1);go(k+1,t+g,d<0?d+mod:d,depth+1);
    }
   }go(0,0,0,0);
 }
 // A nonzero true value could fingerprint to zero; store this bucket too.
 for(const X of rows)walk(X,M,(h,t)=>{find(h+1,true);});log({M,R,C,mod,root,count});
 const touched=new Uint32Array(count);let r=0,vis=0;
 for(const X of rows){
  let n=0;r++;
  walk(X,C,(h,t)=>{const i=find(h+1,false);vis++;if(i<0)return;if(done[i]!==r){done[i]=r;seen[i]=t;touched[n++]=i;}else if(t<seen[i])seen[i]=t;});
  for(let j=0;j<n;j++){const i=touched[j];acc[i]+=C+1-seen[i];}
 }
 let high=0;for(const x of acc)high=Math.max(x,high);log({lower:R*(C+1)-high,vis});
}
```

```js
function(M,R,C,log){
 function prime(n){if(n%2===0)return n===2;for(let p=3;p*p<=n;p+=2)if(n%p===0)return false;return true;}
 let mod=Math.floor(2000000000/M)*M+1;while(!prime(mod))mod-=M;
 const b=BigInt(mod);
 const pow=(a,n)=>{let x=1n;a=BigInt(a);for(;n;n>>=1,a=a*a%b)if(n&1)x=x*a%b;return Number(x);};
 const pf=[];for(let p=2;p<=M;p++)if(M%p===0&&prime(p))pf.push(p);
 let root;for(let g=2;;g++){root=pow(g,(mod-1)/M);if(pf.every(p=>pow(root,M/p)!==1))break;}
 const V=Array.from({length:M},(_,i)=>pow(root,i));
 const canon=h=>Math.min(h,mod-h);
 const size=1<<25,mask=size-1,keys=new Uint32Array(size),acc=new Uint16Array(size),seen=new Uint16Array(size),done=new Uint8Array(size);
 let count=0;const find=(x,insert)=>{let j=(Math.imul(x,2654435761)^x>>>17)&mask;while(keys[j]&&keys[j]!==x)j=(j+1)&mask;if(keys[j])return j;if(!insert)return -1;if(++count>size/2)throw Error("table");keys[j]=x;return j;};
 const rows=Array.from({length:(R+1)/2},()=>[]);
 for(let x=-C;x<=C;x++){const j=(x%R+R)%R;if(j<rows.length)rows[j].push([Math.abs(x),V[(x%M+M)%M],V[(-x%M+M)%M]]);}
 rows.forEach(X=>X.sort((a,b)=>a[0]-b[0]));
 function walk(X,cap,f){
   function go(i,t,h,iH,depth){
    if(depth)f(canon(h),canon(iH),t);
    for(let k=i;k<X.length;k++){
     const [g,z,iz]=X[k];if(t+g>cap)break;
     const a=h+z,d=h-z,u=iH+iz,v=iH-iz;go(k+1,t+g,a>=mod?a-mod:a,u>=mod?u-mod:u,depth+1);if(depth)go(k+1,t+g,d<0?d+mod:d,v<0?v+mod:v,depth+1);
    }
   }go(0,0,0,0,0);
 }
 // A nonzero true value could fingerprint to zero; store this bucket too.
 for(let j=0;j<rows.length;j++)walk(rows[j],M,(h,k,t)=>{find(h+1,true);if(j)find(k+1,true);});log({M,R,C,mod,root,count});
 const touched=new Uint32Array(count), touched2=new Uint32Array(count), seen2=new Uint16Array(size),done2=new Uint8Array(size);
 let r=0,vis=0;
 for(const X of rows){
  let n=0,n2=0;r++;
  walk(X,C,(h,k,t)=>{let i=find(h+1,false);vis++;
   if(i>=0){if(done[i]!==r){done[i]=r;seen[i]=t;touched[n++]=i;}else if(t<seen[i])seen[i]=t;}
   if(r===1)return;
   i=find(k+1,false);
   if(i>=0){if(done2[i]!==r){done2[i]=r;seen2[i]=t;touched2[n2++]=i;}else if(t<seen2[i])seen2[i]=t;}
  });
  for(let j=0;j<n;j++){const i=touched[j];acc[i]+=C+1-seen[i];}
  for(let j=0;j<n2;j++){const i=touched2[j];acc[i]+=C+1-seen2[i];}
 }
 let high=0;for(const x of acc)high=Math.max(x,high);log({lower:R*(C+1)-high,vis});
}
```

Replay: bind the first function to `numeric` and call `numeric(210,11,280,console.log)`; use the second for `numeric(330,13,425,console.log)`. Generated prime and primitive root are checked by exact modular powering and trial division. Unit-cap bounds here are not assertions of the optimal free chart costs.
