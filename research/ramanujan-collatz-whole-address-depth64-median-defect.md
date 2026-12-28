# Global entire-address no-drop return exclusion through 64 odd transitions

The [depth-50 theorem](https://github.com/eliottcassidy2000/math/commit/42f8a301b2a60f837a64dacc51d1544bca5d1f77) and [depth-61 defect-position extension](https://github.com/eliottcassidy2000/each-problem/commit/f6a7a90c821e9b93924d726c451ba8f53eabed81) now extend through **64**. The only strict whole-address return with every preceding odd checkpoint at least the initial positive odd u>1 is (47,19,425), multiplier 9. All lengths 62..64 are certified below; no arbitrary seed cutoff. The proof relies on the previously proved ceilings for every exact valuation r,K slice, not an assumption that a general divergent orbit makes whole-address returns.

## Median-defect slicing
Write e=K-r and ordered excess-halving positions 1<=j_1<=...<=j_e<=r. The source's identity is
C=3^r-2^r+sum_d 2^(d-1+j_d)(3^(r-j_d)-2^(r-j_d)).
Given the terminal-odd residue u=(2^K-C)3^(-r) modulo 2^(K+1), each ordered defect contributes a separate additive residue. Fix the median defect at j_{floor(e/2)+1}=m. The preceding list is confined to [1,m] and following list to [m,r], so both halves already satisfy the inter-list order. Include the median term once. For each m sort just the right residual list; binary search the circular residue interval forcing U<u<=U(r,K). No extra compatibility test is needed, and no full-sized array is ever stored. At e=9, r=64, peak right list C(67,4)=766,480, versus unconditioned size C(68,5)=10,424,128 (factor 13.6). Total left queries and right rows each equal the latter count across median slices. Empty lists and e=0 are treated explicitly. These are exact integer counts.

## Census
Keep the prior depth-61 dense ceiling U=376,286,081. The previous depth-12 clipped prefix bank covers all seeds from 101 through U; 49 small odd seeds are separately tested. Extend the physical continuation length to 64. Every higher sector (27 in total) has e<=9 and top<2^(K+1), including the ceiling 851,520,460,698 at (64,68). Apply the median bank to every one. There are 164,393,221,993 nominal full words in these sectors, reduced to 34,388,162 left queries and 22,566,463 right rows across slices; the maximum live right array is 766,480. Zero interval hits. Dense bank: 8,045 prefix cylinders, 9,806,736 actual starting seeds, 91,026,564 physical continuation steps (small paths included); zero new returns.

The near-collision of b*2^K and 3^r is a seed-height envelope, not a witness. Median slicing retains actual order and terminal residue. This is a new bounded-horizon certificate independent of an arbitrary starting height. Larger e remains computationally costly, and no uniform pointwise descent follows.

## Replay
The dense prefix routines are reused from the [published depth-61 source](https://github.com/eliottcassidy2000/each-problem/commit/f6a7a90c821e9b93924d726c451ba8f53eabed81) with the depth bounds and U updated, and the sparse bank is replaced by the median algorithm. BigInt handles all ceilings and modular sums; bounded exact Number arithmetic with BigInt fallback is used for physical replay.
```js
function bank(r){
 let P=3n**BigInt(r),caps=[];
 for(let i=0;i<=r;i++){let num=301n**BigInt(i),den=100n**BigInt(i),k=0;
 while((den<<BigInt(k+1))<=num)k++;caps.push(k)}
 let out=[];
 for(let K=r;K<=caps[r];K++){
 let T=1n<<BigInt(K),b=P/T+1n;if(b<9n)b=9n;b+=(9n-b%8n)%8n;
 let C=0n;for(let i=0;i<r;i++)C+=3n**BigInt(r-1-i)*(1n<<BigInt(Math.min(caps[i],K-r+i)));
 let u=((4n*C+T-P)/(b*T-P)-1n)/4n,n=1n;
 for(let i=1;i<=K-r;i++)n=n*BigInt(K-i)/BigInt(i);out.push([K-r,u,n,r,K]);}
 return out;
}
const R=64,lo=62,L=12,sectors=[];
for(let r=lo;r<=R;r++)sectors.push(...bank(r));
let U=376286081n;
let result=[],steps=0,starts=0,small=0;
function check(u,v,i){let q=4*u+1;for(;i<=R;i++){
 if(v<u)return;
 if(v>2**50){let x=BigInt(u),y=BigInt(v),qq=4n*x+1n;
 for(let j=i;j<=R;j++){if(y<x)return;if(j>=lo&&y>x&&(4n*y+1n)%qq===0n)result.push([j,String(u),String(y)]);if(j<R){y=3n*y+1n;while(!(y&1n))y>>=1n;steps++}}return}
 if(i>=lo&&v>u&&(4*v+1)%q===0)result.push([i,String(u),String(v)]);
 if(i<R){v=3*v+1;while(v%2===0)v/=2;steps++}
}}
for(let u=3;u<101;u+=2){small++;check(u,u,0)}
let cap=[];for(let i=0;i<=L;i++){let P=301n**BigInt(i),D=100n**BigInt(i),k=0;while((D<<BigInt(k+1))<=P)k++;cap.push(k)}
let pref=0;function visit(i,K,C,ceiling){
 if(i===L){pref++;let M=1n<<BigInt(K+1),T=M/2n,P=3n**BigInt(L),inv=1n;
 for(let k=0;k<6;k++)inv=inv*(2n-P*inv)&(M-1n);
 if((inv*P)%M!==1n)throw Error("inverse");
 let a=((T-C)*inv)&(M-1n),start=a;while(start<101n)start+=M;
 let end=Number(ceiling),inc=Number(M),pp=Number(P),tt=Number(T),cc=Number(C);
 for(let u=Number(start);u<=end;u+=inc){starts++;let v=(pp*u+cc)/tt;
 if(!Number.isSafeInteger(pp*u+cc)||!Number.isSafeInteger(v)||v<u||!(v%2))throw Error("prefix");
 check(u,v,L)}return}
 for(let k=1;K+k<=cap[i+1];k++){let K2=K+k,C2=3n*C+(1n<<BigInt(K)),P=3n**BigInt(i+1),T=1n<<BigInt(K2),c=ceiling;
 if(T>P&&C2/(T-P)<c)c=C2/(T-P);if(c>=101n)visit(i+1,K2,C2,c)}
}
visit(0,0,0n,U);

let sparse=sectors.filter(x=>x[1]>U),queries=0,rightCount=0,hits=0,nominal=0n,peak=0;
for(let [e,top,n,r,K] of sparse){
 nominal+=n;
 let M=1n<<BigInt(K+1),T=M/2n,P=3n**BigInt(r),inv=1n;
 for(let k=0;k<8;k++)inv=inv*(2n-P*inv)&(M-1n);
 if((P*inv)%M!==1n||top>=M)throw Error("bounds");
 let base=(T-(P-(1n<<BigInt(r))))*inv&(M-1n);
 let f=Array.from({length:e},(_,d)=>Array.from({length:r+1},(_,j)=>
   (-((1n<<BigInt(d+j))*(3n**BigInt(r-j)-(1n<<BigInt(r-j))))*inv)&(M-1n)));
 const median=e?Math.floor(e/2):-1;
 for(let m=(median<0?0:1);m<=(median<0?0:r);m++){
  let right=[];
  function rr(d,j,x){
    if(d===e){right.push(x);return}
    for(let k=j;k<=r;k++)rr(d+1,k,(x+f[d][k])&(M-1n));
  }
  rr(median+1,m||1,0n);right.sort((a,b)=>a<b?-1:a>b?1:0);
  rightCount+=right.length;peak=Math.max(peak,right.length);
  function lower(v){let p=0,q=right.length;
    while(p<q){let m=(p+q)>>1;if(right[m]<v)p=m+1;else q=m}return p}
  let mid=median<0?0n:f[median][m];
  function hitRange(a,b,x){
    for(let z=lower(a),end=lower(b+1n);z<end;z++){
     hits++;
     let u=(base+x+mid+right[z])&(M-1n);if(u<=U||u>top)throw Error("range");
     let v=u,ok=true,KK=0;
     for(let i=0;i<r;i++){v=3n*v+1n;while(!(v&1n)){v>>=1n;KK++}if(v<u){ok=false;break}}
     if(ok&&KK===K&&v>u&&(4n*v+1n)%(4n*u+1n)===0n)result.push([r,String(u),String(v)]);
    }
  }
  function ll(d,j,x){
    if(d===Math.max(0,median)){
      queries++;let a=(U+1n-base-mid-x)&(M-1n),b=(top-base-mid-x)&(M-1n);
      if(a<=b)hitRange(a,b,x);else{hitRange(a,M-1n,x);hitRange(0n,b,x)}return;
    }
    for(let k=j;k<=m;k++)ll(d+1,k,(x+f[d][k])&(M-1n));
  }
  ll(0,1,0n);
 }
}
console.log({lo,R,U:String(U),pref,starts,steps,small,sparse:sparse.length,nominal:String(nominal),queries,rightCount,hits,peak,result});
```
## Archive connections
- [Height-volume envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/README.md), [same-address budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md): retain actual slice and seed before summing.
- [Ternary valuation quotient spectrum](https://github.com/eliottcassidy2000/math/commit/1aa809fc22898379457bb698b3e775e69b5d53de) and [Plasma L9960](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/models_computation/burst_compression/L9960_three_step_binary_macro_exclusion/_index.md): finite common-address returns differ from a single immortal positive macro tape; neither source implies the other.
- [Physical word recurrence obstruction](https://github.com/eliottcassidy2000/each-problem/commit/93617a74fed18815d979fce6e8a13ce99a28d6eb): a finite collection of words cannot sustain an infinite nested chain. Enlarging the word bank still does not force a general orbit into such a chain.
- Exchange 8 (characters 64873–86585) read in full: compressed circle z_n=-exp(2pi i/n) labels primitive root order with an accumulation at the cut; divisibility is inclusion of cyclic groups, not a primality test from a coarse angle. Mod-24 unit group is C2^3; binary tetrahedral group of order 24 is not that group. Euler product in Re(s)>1 is an exact harmonic representation, not a proof of RH or developmental causality. Related typed carriers are recorded separately.
