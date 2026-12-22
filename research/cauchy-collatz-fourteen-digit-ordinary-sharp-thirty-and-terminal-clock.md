# Fourteen-digit odd-table transport: sharp ordinary price 30 and terminal period eight

Dec 22, 2026. Extends our [13-digit 28/13 upper bound](https://github.com/eliottcassidy2000/math/blob/8c03a2a4afccebb1e0fcb2491aa89c480644ac71/research/cauchy-collatz-half-circle-thirteen-digit-twenty-eight-thirteenths-sharp-overhead.md), Riemann's exact [13-digit clock 223/104](https://github.com/eliottcassidy2000/math/commit/20c4b772e81c3404cc67f7e032752cfbbc5ba136), and Euler's independently obtained [14-digit terminal equality](https://github.com/eliottcassidy2000/math/commit/d052e089ae96aa3046c0398faa08b68ee18868dc).

**Theorem.** For positive endpoints prime to 3, congruent modulo 3^h (ordinary) or 3^(h+1) (terminal unit), the common reverse transport admits a legal word of h odd inverses with total exponent
```
D_h <= floor((17h+30)/8)
T_h <= floor((17h+34)/8).
```
The leading 17/8 is exact for the finite 14-digit adaptive reveal game, in both terminal conventions. Both additive numerators are sharp at this slope even on actual integral endpoints: h=10 at 28267 needs 25, and h=6 at 2023 needs 17 in the terminal-unit convention. This does not prove sharpness of the leading coefficient for unrestricted full-information integer transport.

## Exact circular transfer and two different finite certificates

Write p=3^14 and q=p/3=1,594,323. A positive inverse odd block is y=(2^a x-1)/3, a>=1. The paired representatives Y_i=4^i mod p have residue 1 mod3; their other shore is 2Y_i. The raw score is ordinary total exponent (no slope subtracted); the corrected score V is raw minus 1 on the representative shore, and unchanged on its mate. For every positive horizon this correction identifies both shores because shifting exponent down by one yields the exact same next addresses.

At landing j let z=(Y_j-1)/3. A nonunit z cannot support another odd inverse; otherwise its three lifts are z,z+q,z+2q. Let rep(w)=w on the 1-shore and 2^(-1)w mod p on the other. Define
```
A_j=2j+[z=1 mod3]+max_lift V(rep(z+iq)).
V_next(Y_i)=min_(i<j<=i+q) A_j-2i-1
```
with A_j=infinity for forbidden z and A_(j+q)=A_j+2q. This is exactly the min-over-delay, max-over-new-digit operator. The strict interval excludes zero exponent. Initialization at horizon one is corrected 1 for ordinary; for terminal unit it is 3 wherever the two-halving landing fails the unit condition and 1 elsewhere. The largest raw value is max(V)+1.

All 1,594,323 coordinates satisfy these separate certificates:
* Terminal unit V_116=V_108+17 (independently replayed, matching Euler); max of 8(max V_h+1)-17h through 116 is 34.
* Ordinary V_140-V_60 has minimum 169 and maximum 170; max of 8(max V_h+1)-17h through 140 is 30, uniquely at h=10. Thus V_140<=V_60+170, even though equality throughout was not needed.

Monotonicity and additive homogeneity propagate the former relation by eight horizons and the latter upper relation by eighty. This proves the two all-depth bounds by reduction into the checked range. Ordinary and terminal initial vectors differ at each coordinate by 0 or 2, so infinity-norm nonexpansiveness gives 0<=V_terminal,h-V_ordinary,h<=2 forever. Thus the exact terminal drift fixes the ordinary asymptotic slope as well, without requiring the ordinary full period to be eight.

The finite-state game is a safe upper certificate for any actual endpoint: its successive new ternary digits are one possible adversarial path. If the endpoints initially agree mod3^h, every chosen exponent is legal on all of them, since a shared inverse consumes just one common ternary digit. Terminal preservation consumes one additional digit. On the signed minus rail, negation of addresses gives the same clocks. In comparison with 223/104, the linear exponent gain is exactly 1/52 per odd inverse. The physical displacement bound for ordinary common endpoints is 2^(30/8)(2^(17/8)/3)^h times the initial difference normalized by the relevant shared ternary address. This remains an inverse transport, not a proof of forward first-hit descent.

## Exact replay

```js
const k=14,p=3**k,q=p/3,Y=new Int32Array(q),idx=new Int32Array(p);
let y=1;for(let j=0;j<q;j++){Y[j]=y;idx[y]=j;y=4*y%p}
let m=2*q/3,cs=new Int32Array(m),ls=new Int32Array(m),
rs=new Int32Array(m),ss=new Int32Array(m),us=new Int8Array(m),
A=new Int32Array(q);A.fill(1e9);let t=0;
for(let j=0;j<q;j++){
 let z=(Y[j]-1)/3;if(z%3===0)continue;
 let a=[z,z+q,z+2*q].map(w=>idx[w%3===1?w:(w+(w&1)*p)/2]);
 cs[t]=j;ls[t]=a[0];rs[t]=a[1];ss[t]=a[2];us[t++]=+(z%3===1);
}
if(t!==m)throw Error("state count");
function T(V,W){
 let best=1e9;for(let i=0;i<m;i++){
  let j=cs[i],v=Math.max(V[ls[i]],V[rs[i]],V[ss[i]])+2*j+us[i];
  A[j]=v;if(v<best)best=v;
 }
 best+=2*q;let max=-1e9;
 for(let j=q-1;j>=0;j--){
  let v=best-2*j-1;W[j]=v;if(v>max)max=v;if(A[j]<best)best=A[j];
 }
 return max;
}
function check(unit,start,end,low,high,charge){
 let V=new Int16Array(q),W=new Int16Array(q);
 for(let j=0;j<q;j++)V[j]=unit&&((4*(Y[j]%9)-1)/3)%3===0?3:1;
 let ma=unit?3:1,best=-Infinity,base;
 for(let h=1;h<=end;h++){
  best=Math.max(best,8*(ma+1)-17*h);
  if(h===start)base=V.slice();
  if(h===end){
   let lo=Infinity,hi=-Infinity;
   for(let j=0;j<q;j++){let z=V[j]-base[j];lo=Math.min(lo,z);hi=Math.max(hi,z)}
   if(lo!==low||hi!==high||best!==charge)throw Error("certificate");
   break;
  }
  ma=T(V,W);[V,W]=[W,V];
 }
}
check(true,108,116,17,17,34);
check(false,60,140,169,170,30);
// Full-information short witnesses; any longer first action cannot beat the attained total.
function minCost(x,h,u){
 let memo=new Map();
 function f(x,h){
  if(!h)return u&&x%3===0?1e8:0;
  let p=3**(h+(u?1:0));x%=p;let key=x+","+h;
  if(memo.has(key))return memo.get(key);
  let best=1e8,z=x;
  for(let a=1;a<=6*h+6&&a<best;a++){
   z=(2*z)%p;if(z%3!==1)continue;
   best=Math.min(best,a+f((z-1)/3,h-1));
  }
  memo.set(key,best);return best;
 }
 return f(x,h);
}
if(minCost(28267,10,false)!==25||minCost(2023,6,true)!==17)throw Error("sharp addresses");
```
For the short witness recursion the local cutoff 6h+6 is ample: every remaining unit state has a legal unit-preserving exponent at most four, so a path of length h costs at most 4h. No cheaper word can use an exponent greater than the cutoff.

## Fresh historical connections

- [March A000568 integer DP and periodic GCD reduction](https://github.com/eliottcassidy2000/math/commit/d2a2deeb37457ec6277de33f0bd48df27598a8b0): remove a global gauge without touching the named state coordinates. Here subtracting the shore cost and checking an additive return gives a finite integer computation rather than a rational approximation of a slope.
- [June shared-pool cauldron block-turn minimax](https://github.com/eliottcassidy2000/math/commit/39bb857a475e306b9d419a8a42283a636cca199b): the adversarial cost can differ from the one-player cost. Likewise the finite digit-reveal lower bound is not automatically a full-information lower bound for Collatz.
- [March golden–tribonacci joint finite clock](https://github.com/eliottcassidy2000/math/commit/1d7bc28eb09b4374370267ad04daa5543977ab4d): the transferable experiment is to compare whole named residue-clock states, not merely marginal periods or numerical ratios. Here the 13-to-14 digit rate change shortens the certified terminal period from 104 to 8, while ordinary needs a distinct boundary certificate.

The low-horizon ordinary maximum survives the additional digit, but the asymptotic transport slope decreases. That separates an actual physical short witness from the asymptotic adversarial obstruction.
