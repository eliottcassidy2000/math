# Erdős #11: discounting the low ordinary rows raises the finite-cover barrier to 288

2026-12-11 · Lagrange

Any one-row-per-prime finite exponent cover of the [Granville–Soundararajan type](https://dms.umontreal.ca/~andrew/PDF/wieferich.pdf) needs at least **288 new base-two Wieferich primes besides 1093 and 3511**. This combines [Shannon's 281 cross-order certificate](https://github.com/eliottcassidy2000/math/commit/0a3904aba60a1e4b87e276d579290654eb6db78a) with the [shared core-deficit argument](lagrange_erdos11_core_deficit_multislot_259_20261211.md) and [Parmenides's compulsory-pair refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1796953035587989). The new step applies the *selected-prime* discount to the ordinary low-order part of the old budget as well. This does not exclude isolated counterexamples.

## 1. The selected batch also discounts the largest ordinary terms

Retain the six-row core of period \(M=49140\) with covered density \(C\le C_0=13348/M\), and add any missing core rows. Write \(C=C_0-\delta\). For a noncore modulus \(h\), let \(F_h\) be the core rows coprime to \(h\). The subunion of \(F_h\) has density at least
\[
 \max\left(A_h,\ \sum_{d\in F_h}\frac1d-\frac{\mathbf1_{\{20,21\}\subset F_h}}{420}-\delta\right),
\]
where \(A_h\) is the aligned union density. Indeed 20 and 21 have compulsory overlap \(1/420\). If either row is omitted from \(F_h\), adding the omitted rows increases the overlap deficit by at least \(1/420\) when the second row of this pair is added. If both are present, the total overlap deficit bounds the subset's deficit by \(1/420+\delta\). Both bounds hold after conditioning on a residue modulo \(h\). Denote this lower bound at \(\delta=0\) by \(L_h\).

As in Shannon's certificate, branch on multiplicities \(k_q\) at selected prime orders \(q\ge127\), all coprime to the core. We may use distinct residues within a group: replacing duplicates by unused residues cannot weaken a cover. Put \(Q=\prod_q(1-k_q/q)\), and let \(Q_h\) be the same product omitting the factors with \(q\mid h\). The union of the selected groups with the core is exactly \(1-(1-C)Q\); for any unselected row of modulus \(h\), its remaining mass is at most \(Q_h(1-L_h+\delta)/h\). The latter is valid since the retained old core coordinates and all selected prime orders not dividing \(h\) are mutually independent between these two blocks, also conditional on the row.

Now take an ordinary prime \(p<127\) outside the core. Its modulus is \(d=p\,\operatorname{ord}_p(2)\) and every prime factor of \(d\) is below 127. Hence \(Q_d=Q\) for **every** such ordinary term. Their aggregate should be counted at \(Q\sum(1-L_d+\delta)/d\), not at full mass. These few primes account for over \(0.041295077\) of the inherited \(0.047122817\) ordinary raw budget. At \(\delta=0\), the replay bounds their *already core-discounted* sum by \(0.037180413\). Other ordinary rows are left without the selected-prime discount; for \(127\le p\le32768\) we do apply their individual core discount, saving at least \(0.000583069\).

## 2. Substituting the optimum core density is still safe

For the finite new rows through order 850, a modulus shares at most one selected prime. Thus \(Q_h\le Q\Lambda\) with \(\Lambda=\max_q(1-k_q/q)^{-1}\) bounded by using each full order capacity. For the new tail \(h>850\) we simply use \(1/h\), independent of the core. An upper coefficient of \(\delta\) in the combined estimate is
\[
 -Q+Q\Lambda W_{\rm new}+QW_{\rm low}+W_{\rm high},
\]
where the three \(W\)'s denote raw reciprocal masses of new, low ordinary and high ordinary rows, respectively. Use the top 287 raw capacities for \(W_{\rm new}\), the inherited total ordinary bound also for \(W_{\rm low}\), and the same total minus a downward-rounded low subtotal for \(W_{\rm high}\). Also \(Q\ge1-\sum_q k_q/q\). With full possible multiplicities in these last two tests, the replay proves \(\Lambda W_{\rm new}+W_{\rm low}+W_{\rm high}/Q\le 0.957230299<1\). Therefore the maximum of this upper bound occurs at \(\delta=0\), even though the low and high ordinary terms now have different \(Q\)-multipliers.

The rest is the [281 certificate's upper bound](https://github.com/eliottcassidy2000/math/commit/0a3904aba60a1e4b87e276d579290654eb6db78a): for the remaining \(a\) slots, charge the untracked tail at \(a/851\), sum the best remaining known excess weights, then use the better of a uniform worst-factor correction or the additive corrections at multiples of selected primes. Cyclotomic order capacities are recomputed using the published [Dorais–Klyve cutoff](https://cs.uwaterloo.ca/journals/JIS/VOL14/Klyve/klyve3.html) and stripping primes up to \(2^{20}\). The only inherited numerical inputs are the two ordinary raw bounds below and above \(2^{20}\), from the [cyclotomic capacity certificate](https://github.com/eliottcassidy2000/math/commit/0e6e36822851604cee9172c369c1aad6adf6c5ce).

## Exact replay

The certificate excludes 287 new rows in 4,568,223 nodes, with largest rounded leaf bound \(999999998/10^9\). All rounding is outward. The new ordinary correction uses primes below 127 and the additional core-only savings at primes through 32768. No exclusion of 288 rows is claimed.

```js
const P=6700000000000000n,B=2**20,N=850,M=49140,c=13348;
const flags=new Uint8Array(B+1),pr=[];
for(let p=2;p<=B;p++)if(!flags[p]){pr.push(BigInt(p));for(let q=p*p;q<=B;q+=p)flags[q]=1;}
function isqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const phi=[0n],info=[],mods=[6,20,21,156,364,1755],core=Array(64).fill(0),forced=Array.from({length:64},(_,s)=>mods.reduce((v,d,j)=>v+(s>>j&1?M/d:0),0)),deficit=mods.reduce((v,d)=>v+M/d,0)-c;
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
  info.push([h,k,free,!flags[h],free?M-c:M-Math.max(core[s],forced[s]-((s&6)===6?deficit:0))]);
 }
}
const down=(x,y)=>{const q=Math.floor(x/y);
 if(!Number.isSafeInteger(x)||!Number.isSafeInteger(q*y)||!Number.isSafeInteger((q+1)*y)||!(q*y<=x&&x<(q+1)*y))throw Error('rounding');return q;};
const up=(x,y)=>down(x+y-1,y);

const S0=1000000000, B0=BigInt(S0), bm=BigInt(M);
const rawOrd=47122817;
function numerator(d){
 if(gcd(d,M)===1)return c;
 let s=0;for(let j=0;j<6;j++)if(gcd(d,mods[j])===1)s|=1<<j;
 return Math.max(core[s],forced[s]-((s&6)===6?deficit:0));
}
const ordBefore=32768, primeFirst=127;
function mp(a,e,m){let y=1;for(;e;e>>=1,a=a*a%m)if(e&1)y=y*a%m;return y;}
let lowRaw=0,lowUpper=0,highSave=0;
for(const pp of pr){
 const p=Number(pp);if(p>ordBefore)break;
 if([2,3,5,7,13,1093,3511].includes(p))continue;
 let o=p-1,s=p-1;
 for(const qq of pr){const q=Number(qq);if(q*q>s)break;if(s%q===0){while(s%q===0)s/=q;while(o%q===0&&mp(2,o/q,p)===1)o/=q;}}
 if(s>1)while(o%s===0&&mp(2,o/s,p)===1)o/=s;
 const d=p*o, n=BigInt(numerator(d)), bd=BigInt(d);
 if(p<primeFirst){lowRaw+=Number(B0/bd);lowUpper+=Number((B0*(bm-n)+bm*bd-1n)/(bm*bd));}
 else highSave+=Number(B0*n/(bm*bd));
}
function certify(info,K,limit=3000000){
 const S=1000000000,M=49140,c=13348,base=up(S*c,M)+rawOrd-lowRaw-highSave,tail=1175089;
 const arr=info.flatMap(([h,k,free,prime,num])=>Array.from({length:k},()=>({h,n:num,prime})))
               .sort((a,b)=>b.n*a.h-a.n*b.h).map(z=>({...z,w:up(S*z.n,M*z.h)})).filter(x=>x.w>tail);
 const by=new Map;arr.forEach((a,i)=>{const t=by.get(a.h)??[];t.push(i+1);by.set(a.h,t);});
 const test=info.filter(t=>t[3]&&by.has(t[0])).map(([h,m])=>[h,m,arr.reduce((a,x)=>a+(x.h!==h&&x.h%h===0?x.w:0),0)]);
 
 const rawSlots=info.flatMap(([h,k])=>Array(k).fill(up(S,h))).sort((a,b)=>b-a);
 const rawNew=rawSlots.slice(0,K).reduce((s,w)=>s+w,0);
 if(rawSlots[K-1]<=tail)throw Error("raw cutoff");
 const qloss=test.reduce((s,[h,m])=>s+up(S*m,h),0);
 const worst=Math.max(...test.map(([h,m])=>up(S*h,h-m)));
 if(test.some(([h,m])=>h<primeFirst||m>=h))throw Error("selected");
 // Verify monotonicity with small integer factors (all tests round outward).
 const mono=up(rawNew*up(worst,1000),1000000)+rawOrd+up((rawOrd-lowRaw)*1000000,down(S-qloss,1000));
 if(mono>=S)throw Error("monotonic");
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
   const U=base+up(lowUpper*hi,T)+up(gamma*(T-lo),T)+rem*tail+Math.min(up(t*L,T),up((t+ex)*hi,T));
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
 go(0,0,T,T,0,1,0);return {K,n,peak,fail,lowRaw,lowUpper,highSave,mono};
}

const result=certify(info,287,5500000);
if(result.fail||result.n!==4568223||result.peak!==999999998||
   result.lowRaw!==41295077||result.lowUpper!==37180413||
   result.highSave!==583069||result.mono!==957230299)throw Error(JSON.stringify(result));
console.log(result);
```
