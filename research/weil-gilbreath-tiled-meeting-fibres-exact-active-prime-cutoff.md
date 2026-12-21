# Tiling the four-lift board: a sharp forced-prime condition

Tile the [six-site four-lift board](https://github.com/eliottcassidy2000/math/blob/df68d2c7e64600d46c0798d6e388b51a7f0cbfdf/research/weil-gilbreath-full-four-lift-fibre-minimum-slope-common-wheel.md) by using r consecutive blocks `0?1`. This gives 2^r marked lifts of one fixed unmarked board. At each odd prime q>=5, a precise interval threshold determines whether **all** lifts require the slope to be zero modulo q. This is a common-wheel condition, not a wheel test for just one selected stencil.

## The simultaneous local wheel

In half-offset units, the raw candidate union for slope M is
```
    3M[0,r−1] + {0,M,M+1,2M+1}.
```
For an active prime q>=5, q ∤ M, divide the union by 3M modulo q. It becomes four translates of J=[0,r−1] at
```
   0, a, b, a+b,     a=1/3, b=(1+1/M)/3  (mod q).
```
Sort their distinct starting residues around the q-cycle. If successive cyclic gaps are g_i, there are exactly Σ max(0,g_i−r) safe translation residues. In fact the interval beginning at the most recent start covers the first r places after it, and no earlier start can cover more of that gap. The formula also works when r>=q (everything covered).

The pair 0,a by itself covers all residues exactly when r>=q−||a||_q, where ||a||_q is the smaller of the two cyclic distances from zero. In that range **every** nonzero slope fails. Below it borrow the two-block degeneracy M=−1 modulo q, giving b=0. The union is then precisely that pair, so an active slope is still locally possible. Thus the exact forced-prime criterion is
```
   q | M is forced iff
   r >= (2q+1)/3 for q≡1 (mod 3),
   r >= (2q−1)/3 for q≡2 (mod 3).
```
This follows from ||1/3||=(q−1)/3 or (q+1)/3 respectively. At q=3 there are always safe starts for M=0,2 and none for M=1, directly from the four offsets. Local sharpness at distinct primes is simultaneously realizable by CRT: choose M=0 on forced primes and M=−1 on nonforced primes <=4r (except 3). Primes above 4r cannot exhaust the union. Choose an integer representative M>1 and appropriate safe translation residues. Guards plus Dickson would then realize every lift as actual consecutive primes, all at that single slope and starting phase modulo the chosen common wheel. This invokes no unconditional prime-tuple theorem.

## Distinct literal outputs, and the limit of the finite search

For r>=2 no two lifts have the same literal depth-three word. By the [exact two-shore collapse](https://github.com/eliottcassidy2000/math/blob/db5fa3984890bd7da10eb123284102d7ffd04c8d/research/hardy-gilbreath-two-shores-exact-pascal-after-third-row.md), equality would put their binary difference in the kernel of (1+E)^3. Such a difference extends with period four, since (1+E)^4=1+E^4. But the invariant sites 0,2,3,5 already contain all four residues mod four, and the difference vanishes at all of them. Thus it is zero.

For r=3, q=5 is forced, and M=5 passes every prime (the first local possibility is therefore 5). The exact full union wheel gives 6 permitted start phases mod 2310: 547, 757, 1009, 1219, 1471, 1681; this phase list is computed in the replay directly rather than inferred from the observed hits. **Only three of the eight marked words** occur at that slope in the sieve below 150 million. There are four windows, at starts 5,909,737; 6,842,137; 30,858,241; and 45,210,691. The common-wheel full eight-lift fibre has not been observed; in particular this is not the four-lift success extrapolated. For r=4 the first locally admissible slope is 20, giving a separate candidate for sixteen lifts.

The [one-seam forced-prime condition](https://github.com/eliottcassidy2000/math/blob/0e30718ec7cbf9b7a2ad7635539c9412c43f076b/research/lagrange-gilbreath-one-seam-exact-forced-prime-cutoff.md) concerns a single almost-alternating selected word. Here the cutoff is for the union of many selected words. [Fermat's finite common-wheel selector](https://github.com/eliottcassidy2000/abstract-structures/blob/3f3f1898611a4dc3ea319b5a7f6b4b9188334b2c/abstract-concepts/same-wheel-unequal-shore-selector.md) is the one-choice analogue. [Hardy's balanced cubic trade](https://github.com/eliottcassidy2000/math/blob/0c874c189df383d4d6a4178c159fa11908980d01/research/hardy-gilbreath-balanced-cubic-trade-and-pascal-quotient.md) preserves the selected shadows instead; the tiled fibre keeps the candidate board and does not assume that much. These are bulk constraints, not a leading-wall or growing-height theorem.

```js
function mod(a,p){return (a%p+p)%p;}
const primes=[5,7,11,13,17,19,23,29,31,37,41,43,47];
for(const p of primes){
 const inv=a=>{for(let b=1;b<p;b++)if(a*b%p===1)return b;throw Error("unit");};
 const a=inv(3), norm=Math.min(a,p-a);
 for(let r=1;r<=p+1;r++){
  let forced=true;
  for(let m=1;m<p;m++){
   let S=new Set();for(let j=0;j<r;j++)for(let t of [0,m,m+1,2*m+1])S.add(mod(3*m*j+t,p));
   let starts=[...new Set([0,a,mod(a+inv(3*m%p),p),mod(2*a+inv(3*m%p),p)])].sort((a,b)=>a-b);
   let holes=starts.reduce((sum,s,j)=>sum+Math.max(0,(j+1===starts.length?starts[0]+p:starts[j+1])-s-r),0);
   if(holes!==p-S.size)throw Error("gap");
   if(holes)forced=false;
  }
  if(forced!==(r>=p-norm))throw Error("cutoff");
 }
}
function scan(){
const U=150000000,B=new Uint8Array(U>>1),P=[];
for(let n=3;n<U;n+=2)if(!B[n>>1]){P.push(n);if(n*n<U)for(let j=n*n;j<U;j+=2*n)B[j>>1]=1;}
let groups=new Map(), phase210=new Map();
for(let i=0;i+8<P.length;i++){
 if(P[i+8]-P[i]!==82)continue;
 let mask=0,ok=true;
 for(let j=0;j<9;j++){let z=(P[i+j]-P[i])/2-5*j;
  if(j%3===1&&z>=0&&z<=1)mask|=z<<Math.floor(j/3);
  else if(z!== +(j%3===2)){ok=false;break;}
 }
 if(!ok)continue;
 for(let [d,map] of [[2310,groups],[210,phase210]]){
  let k=P[i]%d,a=map.get(k);if(!a){a=Array(8).fill(0);map.set(k,a);}
  if(!a[mask])a[mask]=P[i];
 }
}
const resum=(m)=>[...m].sort((a,b)=>a[0]-b[0]).map(([k,x])=>[k,x.filter(Boolean).length,x]);
return {U,all:resum(groups),relax:resum(phase210),np:P.length};}
const z=scan();
if(z.np!==8444395||z.all.reduce((s,r)=>s+r[1],0)!==4)throw Error("sieve");
const union=[0,10,12,22,30,40,42,52,60,70,72,82], qs=[2,3,5,7,11];
const A=Array.from({length:2310},(_,i)=>i).filter(a=>qs.every(q=>union.every(b=>(a+b)%q)));
console.log(A,z.all);
```
