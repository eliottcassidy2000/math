# Erdős #11: pairwise CRT discounts require at least 281 new Wieferich rows

With the published [Dorais–Klyve search](https://cs.uwaterloo.ca/journals/JIS/VOL14/Klyve/klyve3.html), any finite exponent cover for [Erdős #11](https://conjectures.io/problems/erdos11-erdos-11) requires at least **281 distinct base-two Wieferich primes besides 1093 and 3511**. This improves the [253 certificate](https://github.com/eliottcassidy2000/math/commit/161912d2ac3f0a38184771ab03349be02bbf3472) and the concurrent [259 refinement](https://github.com/eliottcassidy2000/math/commit/d332177c5a5b7c3c9317606bec56dc84f3ab8d83), for the finite covering route of [Granville–Soundararajan](https://dms.umontreal.ca/~andrew/PDF/wieferich.pdf#page=5); it does not rule out isolated counterexamples. The payoff here is to charge overlaps **between** a fixed batch of prime-order rows and the remaining possible rows rather than discount them only inside the fixed batch.

## The available slots and their baseline weights

Use the core period M=49140 and the six old orders 6,20,21,156,364,1755 from the [exact core paper](https://github.com/eliottcassidy2000/math/commit/881df69858c42713c0db081623bf42f61e0922e1). Its covered density is at most c/M with c=13348. If an original bank omits old rows, add them before upper bounding. The inherited ordinary-prime bounds outside the core are 46637867960/10^12 below 2^20 and 484948507/10^12 for the tail from the [cyclotomic capacity paper](https://github.com/eliottcassidy2000/math/commit/0e6e36822851604cee9172c369c1aad6adf6c5ce). Together these baseline terms are at most 318754889/10^9.

Put P=6.7·10^15, B=2^20 and N=850. For an order h≤N, strip the primes ≤B from Φ_h(2), leaving R. Each new Wieferich prime with that order contributes its square to R and is at least P. Thus at most k slots are available, where k is largest with R≥P^(2k). If R is nonsquare and R<(B+1)P^(2k), remove one more slot: the quotient by k squared factors would have to contain a prime >B. At orders above N we permit as many rows as needed and charge each at 1/(N+1).

For a row of order h coprime to M, its baseline marginal weight is (1−c/M)/h. The whole coprime-to-M union is independent of the old core, and replacing the core's actual coverage C by c/M gives an upper bound before estimating that union. For any other h, the baseline weight is (1−m_h/M)/h, where m_h counts the union of the zero-residue classes of the old orders coprime to h. As in the 253 proof, aligning all old residues in each CRT coordinate can only shrink that union; hence m_h/M is a valid lower bound on the fraction of the row already covered.

## Cross-discount the unassigned rows

Without loss of generality the k classes assigned at any one modulus are distinct: if two coincide, drop the redundant rule, still leaving a cover with at most the tested number of rows. Branch on the exact number k_p of selected rows at prime orders p≤N whose baseline weights exceed the high-order tail. These tested primes are coprime to M and satisfy p²>N. Their union on the free coordinates has exact density 1−Q, where
```
                   Q = product_p (1−k_p/p).
```
Charge that union (1−c/M)(1−Q). For a remaining known order h≤N, every fixed prime order not dividing h is independent of the row even after imposing its coprime part of the old board. Therefore its incremental weight is at most the baseline weight times Q, except that if one of the fixed p divides h that factor 1−k_p/p is removed. There can be at most **one** such p because all tested primes have p²>N. This is the hinge of the certificate: it makes the correction additive in the primes.

Let a bound the remaining row count, t=1/(N+1) (rounded up on the integer scale), and let V be the sum of the best a remaining baseline weights, padding by t and discarding known weights below t. Let V_p sum the baseline weights of all known above-tail slots at multiples of p other than p. Two safe upper bounds for the remaining contribution are
```
 a t + (V−a t) Q / min_p(1−k_p/p),
 a t + Q [(V−a t) + sum_p (k_p/(p−k_p)) V_p].
```
Use the minimum, clipping the uniform multiplicative factor in the first bound at one. The tail term covers rows of h>N and any known weight already below t. For a selected known row with baseline w>t and relative multiplier λ≤1, write λw≤t+λ(w−t). The second bound pays for the exception by adding (k_p/(p−k_p))w when p|h, and summing this correction over *all* potentially relevant multiples. Other ordinary rows are already included in the baseline. Thus neither formula supposes independence between two arbitrary composite new orders.

## Exact replay

The code uses BigInt to generate the cyclotomic cofactors and checks divisions used for directed rounding. A Fenwick tree of capacities and weight totals merely accelerates the sum of the largest remaining weights. Maintain both a downward and an upward rounded Q: the fixed-union charge uses the former and the remaining-row multipliers the latter. The exhaustive tree excludes a bank of at most 280 rows. It uses 2,488,132 nodes; the largest pruned upper bound is 999999998/10^9.

```js
const P=6700000000000000n,B=2**20,N=850,M=49140,c=13348;
const flags=new Uint8Array(B+1),pr=[];
for(let p=2;p<=B;p++)if(!flags[p]){pr.push(BigInt(p));for(let q=p*p;q<=B;q+=p)flags[q]=1;}
function isqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const phi=[0n],info=[],mods=[6,20,21,156,364,1755],core=Array(64).fill(0);
for(let s=1;s<64;s++)for(let i=0;i<M;i++)if(mods.some((d,k)=>(s>>k&1)&&i%d===0))core[s]++;
for(let h=1;h<=N;h++){
 let z=(1n<<BigInt(h))-1n;
 for(let d=1;d<h;d++)if(h%d===0){if(z%phi[d])throw Error('cyclotomic');z/=phi[d];}phi[h]=z;
 if(z<P*P)continue;
 for(const p of pr){if(z<P*P)break;while(z%p===0n)z/=p;}
 let k=0,t=1n;for(;t*P*P<=z;k++)t*=P*P;
 if(k&&z<t*BigInt(B+1)&&isqrt(z)**2n!==z)k--;
 if(k){let s=0;for(let j=0;j<6;j++)if(gcd(h,mods[j])===1)s|=1<<j;
  const free=gcd(h,M)===1;
  info.push([h,k,free,!flags[h],free?M-c:M-core[s]]);
 }
}
const down=(x,y)=>{const q=Math.floor(x/y);
 if(!Number.isSafeInteger(x)||!Number.isSafeInteger(q*y)||!Number.isSafeInteger((q+1)*y)||!(q*y<=x&&x<(q+1)*y))throw Error('rounding');console.log(q);};
const up=(x,y)=>down(x+y-1,y);
function certify(info,K,limit=3000000){
 const S=1000000000,M=49140,c=13348,base=318754889,tail=1175089;
 const arr=info.flatMap(([h,k,free,prime,num])=>Array.from({length:k},()=>({h,n:num,prime})))
               .sort((a,b)=>b.n*a.h-a.n*b.h).map(z=>({...z,w:up(S*z.n,M*z.h)})).filter(x=>x.w>tail);
 const by=new Map;arr.forEach((a,i)=>{const t=by.get(a.h)??[];t.push(i+1);by.set(a.h,t);});
 const test=info.filter(t=>t[3]&&by.has(t[0])).map(([h,m])=>[h,m,arr.reduce((a,x)=>a+(x.h!==h&&x.h%h===0?x.w:0),0)]);
 const len=arr.length,C=new Int32Array(len+1),W=new Float64Array(len+1);
 function put(i,k){const w=arr[i-1].w*k;for(let j=i;j<=len;j+=j&-j){C[j]+=k;W[j]+=w;}}
 for(let i=1;i<=len;i++)put(i,1);
 let pmax=1;while(pmax*2<=len)pmax*=2;
 function top(k){let a=0,b=0;if(!k)return 0;
   for(let j=pmax;j;j>>=1){const i=a+j;if(i<=len&&C[i]<=k){a=i;k-=C[i];b+=W[i];}}
   return b+k*tail;
 }
 let n=0,peak=0,fail=false;const T=1000000,gamma=up(S*(M-c),M);if(test.some(([h])=>h*h<=850))throw Error();
 function go(i,k,lo,hi,mk,mh,ex){
   if(fail)return;
   if(++n>limit){fail=true;return;}
   const rem=K-k, L=Math.min(T,up(hi*mh,mh-mk));
   const t=top(rem)-rem*tail;
   const U=base+up(gamma*(T-lo),T)+rem*tail+Math.min(up(t*L,T),up((t+ex)*hi,T));
   if(U<S){peak=Math.max(peak,U);return;}
   if(i>=test.length){peak=U;fail=true;return;}
   const [h,r,v]=test[i],ix=by.get(h);
   for(const t of ix)put(t,-1);
   for(let j=Math.min(r,K-k);j>=0;j--){
     const nlo=down(lo*(h-j),h),nhi=up(hi*(h-j),h);
     const nex=ex+up(j*v,h-j);
     if(j*mh>mk*h)go(i+1,k+j,nlo,nhi,j,h,nex);
     else go(i+1,k+j,nlo,nhi,mk,mh,nex);
   }
   for(const t of ix)put(t,1);
 }
 go(0,0,T,T,0,1,0);return {K,n,peak,fail};
}
const q=certify(info,280);
if(q.fail||q.n!==2488132||q.peak!==999999998)throw Error(JSON.stringify(q));
return q;
```

Archive cues: [the tied interior stencil tap](https://github.com/eliottcassidy2000/math/commit/240f6ed96802b59ea918684e77a70f9ec1673728) suggests an exception invisible to one ordinary projection; [the colored cycle-packing partition rule](https://github.com/eliottcassidy2000/math/commit/6e85ac32e58e41d8a84f62121d03547ebc7e4981) suggests treating multiplicities at one order as one marked block; [the finite analytic-rank stencil](https://github.com/eliottcassidy2000/math/commit/fce379a1f81a8cf724a0d9cd47f4d245e47050d6) suggests certifying the finite cut separately from the unscanned tail.
