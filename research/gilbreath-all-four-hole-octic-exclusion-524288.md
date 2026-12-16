# Translation-free four-hole pruning excludes octic cancellation through width 524,288

Combine the [fourth-power-sum obstruction](https://github.com/eliottcassidy2000/math/blob/290f270de911c33481d149f2adbdd92dd5352ae4/research/gilbreath-four-missing-octic-exclusion-16384.md) with the [large-gap and shape approach](https://github.com/eliottcassidy2000/math/blob/cdcc409d924ed2042443d988892ffef0ced4ce71/research/gilbreath-octic-gap-three-8192-divisibility.md). The minimum-price frozen probes with exactly four missing singleton blocks **cannot cancel through degree eight at any dyadic width through 524,288**, regardless of the two gaps. Previously the unrestricted finite cutoff was 16,384. The first remaining dyadic width is 1,048,576, not a construction there.

Write b=P/8. Use the [necessary gap cap](https://github.com/eliottcassidy2000/math/blob/009af09e60d685188226ca40b6fae756ec68b446/research/gilbreath-four-missing-sextic-two-moment-cap-2048.md) 4|xz and (8x−2)z≤b, with 1≤x<z and holes {a,a+x,a+z,a+x+z}. The new point is to apply the divisibility conditions to the **integer-valued binomial basis** before considering any translations, then test both the flipped and the unflipped moments for positivity.

## Prune gaps with translations removed

Put a=2h+e, e∈{0,1}. Subtract 2h from every block index and h from every pair index. In the translated frame the center parameter is q=−2e−x−z. Write R_k for the signed k-th power sum of the full pair indices in this frame, with sign + for the orientation matching the baseline and − for a reversed pair. Write E for the blocked pair indices in the same frame and M_k=R_k+Σ_{j∈E}j^k. All five signed sums R_0,…,R_4 are determined successively from the required moments B_1,…,B_5 in Euler's ledger, subtracting the contribution of the lone signs. Requiring integer power sums is already a useful filter but is not the whole test.

The complete pair range is j=−h,…,b−1−h. For 0≤k≤4 the sum of binom(j,k) on this range is always even: binom(j,k) mod 2 is 8-periodic (also for negative integers), and the sum over a period is binom(8,k+1), which is even. Here 8|b. Passing from unsigned full pairs to signed full pairs changes each integer-valued sum by an even integer. Hence the linear functional taking j^k to M_k must be **even on each of binom(j,k), k=0,…,4**. In particular
```
M2−M1 ≡ 0 (mod 4)
M3−3M2+2M1 ≡ 0 (mod 12)
M4−6M3+11M2−6M1 ≡ 0 (mod 48).
```
These tests include the individual square/cube/fourth-power congruences used in the replay and have no dependence on h. At b=32768 there are no surviving gap/parity/lone-sign records. At b=65536 there are exactly eight, all at gap pairs (16,320), (32,192), (64,128). Their exact allowed translations number 523,344 in total.

## Prune the remaining translations with their two positive measures

Translate the signed moments back by h. If F_k denotes the unsigned full-pair power sum in the original coordinates, the reversed and unreversed subsets must have moment sequences (F_k∓R_k)/2. Test each one. Among the necessary conditions, for a sequence (r,s,q,u,v), are its distinct-index first-sum bounds, nonnegative minors of the moment matrix
```
[r s q; s q u; q u v]
```
and the PSD condition of the 2-by-2 matrix that integrates j(b−1−j) against the squares of all degree-one polynomials. Its entries are (b−1)s−q, (b−1)q−u, (b−1)u−v. These conditions hold for every actual nonnegative collection of indices. None of the 523,344 translations passes. All quantities in these tests are exact integers.

The original [neutral filler argument](https://github.com/eliottcassidy2000/math/blob/290f270de911c33481d149f2adbdd92dd5352ae4/research/gilbreath-four-missing-octic-exclusion-16384.md) embeds a smaller hypothetical octic in a larger dyadic board with the same four holes, so testing the largest width also excludes the smaller ones (alternatively the gap screen rules out b≤32768 with 8|b directly). This is a width bound in frozen virtual probes, not on prime-gap tapes or the anchored wall.

## Replay (Node)

```js
const filter = (x,z,e)=>{
const Z=[e,e+x,e+z,e+x+z], E=[...new Set(Z.map(i=>i>>1))], L=Z.filter(i=>!Z.includes(i^1)).map(i=>i^1);
const q=BigInt(-2*e-x-z), c=i=>BigInt(2*i)+q;
const A=k=>Z.reduce((s,i,j)=>s+((j===0||j===3)?1n:-1n)*c(i)**BigInt(k),0n);
const X=BigInt(x*z),rhs=8n*A(6)+5n*A(4)-2n*X;
if(rhs%12n)return [];
const goals=[16n*X,0n,A(4)+2n*X,0n,rhs/12n];
const D=[[2n],[4n*q+4n,16n],[6n*q*q+12n*q+8n,48n*(q+1n),96n],[8n*q**3n+24n*q*q+32n*q+16n,96n*q*q+192n*q+128n,384n*(q+1n),512n],[10n*q**4n+40n*q**3n+80n*q*q+80n*q+32n,160n*q**3n+480n*q*q+640n*q+320n,960n*q*q+1920n*q+1280n,2560n*(q+1n),2560n]];
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
let ok=[];
for(let m=0;m<1<<L.length;m++){
 if(pop(m)!==L.length/2)continue;
 const R=[];for(let k=0;k<5;k++){
 let n=goals[k]-L.reduce((s,i,l)=>s+((m>>l&1)?1n:-1n)*c(i)**BigInt(k+1),0n);
 for(let j=0;j<k;j++)n-=D[k][j]*R[j];
 if(n%D[k][k])break;R.push(n/D[k][k])
 }
 if(R.length<5)continue;
 const Epow=k=>E.reduce((s,i)=>s+BigInt(i)**BigInt(k),0n);
 if(R.some((r,k)=>(r+Epow(k))%2n))continue;
 if((R[2]-R[1]+Epow(2)-Epow(1))%4n||(R[3]-R[1]+Epow(3)-Epow(1))%12n||(R[4]-R[2]+Epow(4)-Epow(2))%24n)continue;
 const M=R.map((r,k)=>r+Epow(k));if((M[2]-M[1])%4n||(M[3]-3n*M[2]+2n*M[1])%12n||(M[4]-6n*M[3]+11n*M[2]-6n*M[1])%48n)continue;ok.push({m,R,E})
}
return ok;
};
const positive = (a,N)=>{
 const [r,s,q,u,v]=a;if(r<0n||s<r*(r-1n)/2n||s>r*(2n*N-r+1n)/2n||r*q<s*s||q>N*s||s*u<q*q||q*v<u*u||v>N*u)return false;
 if(r*(q*v-u*u)-s*(s*v-u*q)+q*(s*u-q*q)<0n)return false;
 const [A,B,D]=[N*s-q,N*q-u,N*u-v];if(A<0n||D<0n||A*D<B*B)return false;
 return true;
};
const C=[[1],[1,1],[1,2,1],[1,3,3,1],[1,4,6,4,1]];
function run(b){
 const B=BigInt(b), F=[B,B*(B-1n)/2n,B*(B-1n)*(2n*B-1n)/6n,(B*(B-1n)/2n)**2n,(B-1n)*B*(2n*B-1n)*(3n*B*B-3n*B-1n)/30n];
 let branches=0,translations=0,past=0;
 for(let x=1;(8*x-2)*(x+1)<=b;x++)for(let z=x+1;z<=b/(8*x-2);z++){
  if(x*z%4)continue;
  for(let e=0;e<2;e++)for(const {R,E} of filter(x,z,e)){
   branches++;
   for(let h=0;2*h+e+x+z<2*b;h++){
    translations++;const H=BigInt(h);
    const rr=R.map((_,k)=>R.slice(0,k+1).reduce((s,r,j)=>s+BigInt(C[k][j])*r*H**BigInt(k-j),0n));
    const ff=F.map((s,k)=>s-E.reduce((a,i)=>a+(BigInt(i)+H)**BigInt(k),0n));
    if(ff.some((x,k)=>(x-rr[k])%2n))throw Error("nonintegral subset moment");
    if(positive(ff.map((x,k)=>(x-rr[k])/2n),B-1n)&&positive(ff.map((x,k)=>(x+rr[k])/2n),B-1n))past++;
   }
  }
 }
 return [branches,translations,past];
}
if(String(run(32768))!=="0,0,0"||String(run(65536))!=="8,523344,0")throw Error("certificate failed");
```
