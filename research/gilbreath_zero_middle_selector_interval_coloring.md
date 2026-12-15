# The exact zero-middle selector can require three bits on actual prime windows

The [one-bit certificate on 389–431](https://github.com/eliottcassidy2000/math/blob/c73df7d50f17b7edf1ae1071c1f9fae2c48f697f/research/gilbreath-zero-middle-one-bit-certificate-389-431.md) keeps the shared 1-versus-3 choice only on the zero-middle fiber. There is an exact general price for that fiber when the two outside heights agree. This prices **deterministic equality keys for the two arms**, not arbitrary communication protocols or proving the whole cone.

## The shared label and its conflict graph

Suppose the four seed heights are (c,x,y,c), with fixed c. Condition on the middle first fold |x−y|=0, hence x=y. On each arm the first and second nonmiddle heights are both v=|x−c|. Keep the common feasible x values satisfying both arm screens at both levels and their seed screens; let V be the set of their v values. Distinct x with the same reflected height are already indistinguishable for this join. The genuine joined apex in this fiber is 0. Suppose the final centered screen containing zero is the finite progression F={0,s,2s,...,R}. For the special singleton {0}, no extra key is needed.

An equality key on V is exact iff no two distinct v,w with |v−w|∈F receive the same symbol. Indeed such a key collision permits an invalid cross with a nonzero height that passes the final screen; conversely every same-key cross either gives 0 or is rejected by the screen. Thus the conflict graph is a disjoint union of interval graphs: in each residue class modulo s, place [v,v+R] at v, so two distinct vertices conflict iff their closed intervals meet. The minimum number of symbols is exactly
```
max over residues r and intervals [u,u+R] of
  #{ v in V : v ≡ r (mod s), u ≤ v ≤ u+R }.
```
The lower bound is a clique of pairwise incompatible candidates. The matching greedy rule scans each residue separately and reuses the oldest color whenever its last endpoint is farther than R from the new value. Use the same palette across residues. A two-pointer window gets the price after sorting; ceil(log₂(price)) bits are necessary and sufficient for a fixed-length key. This is exact even if the progression's upper bound is too short to make the conflict graph a clique.

For comparison, on the nonzero fiber with endpoints c=0 and d=|x−y|, write m=min(x,y). Ignoring any asymmetric arm filters, the **apex** is d for m≥d and |d−2m| otherwise, regardless of which side is high. This explains why the two-address example could forget orientation; it does not imply the full arm values ever become unnecessary for subsequent joins.

## Actual consecutive-prime screens

Scanning all centered seed depths 2–45 below 100,000, with equal singleton outside screens and a possible zero-middle fiber passing both arms, found 147 qualifying windows. The counts by minimum alphabet size 1,2,3,4,5 are 111,17,12,5,2. Example at depth two: the consecutive primes (47713,47717,47737,47741,47743,47777,47779) give c=0, V={1,3,5,7,9}, and F={0,2,4,6,8,10,12,14,16}. The five candidates form a clique; this model join needs at least five symbols, hence **three bits**. This is a counterexample to uniform one-bit keys for the screened zero-middle model, not a claim that all five candidate heights occur on underlying prime tapes or that the actual wall can have the false values.

Archive draws: the [shared-middle exact join](https://github.com/eliottcassidy2000/math/blob/2eb90ac74c7a161cd93e5e16fa8fa350326448ad/research/gilbreath_shared_middle_two_fold_centered_screen.md) supplies the common-value requirement; the [progression-based CRT screen](https://github.com/eliottcassidy2000/math/blob/6a0f023227288a47949c311c19a92ecc620bfd88/research/gilbreath_shared_middle_progressions_bit_complexity_20261215.md) supplies residue buckets; and the [rank-two Frobenius acquisition result](https://github.com/eliottcassidy2000/math/blob/a0490c2cb58e3fd21c04313d908001f569fc5282/research/project11_restricted_frobenius_erasure_bank_two_three_prime_boundary.md) suggests separating the cost of a compatibility label from that of a full input read. This is a local screen, not a proof of Gilbreath.

```js
console.log((()=>{
const N=100000, mark=new Uint8Array(N), P=[];
for(let j=2;j<N;j++)if(!mark[j]){if(j>2)P.push(j);for(let k=j*j;k<N;k+=j)mark[k]=1;}
const z=P.slice(1).map((p,i)=>(p-P[i])/2),gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function S(t,i){
 let m=z[i],M=m,g=0,q=0;
 for(let u=0;u<=t;u++){let x=z[i+u];m=Math.min(m,x);M=Math.max(M,x);g=gcd(g,x-z[i]);if((u&t)===u)q^=x;}
 if(!g)return [0];let A=[];for(let v=q&(g&-g)?g:0;v<=M-m;v+=2*g)A.push(v);return A;
}
const stats={},ex={};
for(let t=2;t<=45;t++)for(let i=0;i+3+t<z.length;i++){
 const A=S(t,i),D=S(t,i+3);if(A.length!==1||D.length!==1||A[0]!==D[0])continue;
 const c=A[0],u=new Set(S(t,i+2)),L=new Set(S(t+1,i)),R=new Set(S(t+1,i+2)),LL=new Set(S(t+2,i)),RR=new Set(S(t+2,i+1));
 if(S(t+1,i+1)[0]!==0)continue;
 const F=S(t+3,i);if(F[0]!==0)continue;
 const V=[...new Set(S(t,i+1).filter(x=>u.has(x)&&L.has(Math.abs(x-c))&&R.has(Math.abs(x-c))&&LL.has(Math.abs(x-c))&&RR.has(Math.abs(x-c))).map(x=>Math.abs(x-c)))].sort((a,b)=>a-b);
 if(!V.length)continue;
 const stride=F[1]??1,cap=F.at(-1),bins=new Map();
 for(let x of V){let r=x%stride; if(!bins.has(r))bins.set(r,[]);bins.get(r).push(x);}
 let chi=0;for(let A of bins.values())for(let a=0,b=0;b<A.length;b++){while(A[b]-A[a]>cap)a++;chi=Math.max(chi,b-a+1);}
 stats[chi]=(stats[chi]??0)+1;
 if(!ex[chi]|| (chi===1&&V.length>ex[chi].V.length))ex[chi]={t,P:P.slice(i,i+t+5),c,V,F};
}
return {stats,ex};
})());
```

## Extended replay and a conditional unbounded family

The depth-two scan through 50 million gives an example whose **actual** middle difference is zero and whose screen needs twelve tags (four bits): primes (47794793,47794841,47794843,47794891,47794909,47794913,47794931), with V={0,2,...,22}, F={0,2,...,22}, and actual common arm 8. This differs from the earlier five-tag example, where only an alternative branch of the screens has middle zero. The bound still concerns the equality-tag join, not a symbolic evaluator that uses x=y directly.

Conditionally on [Dickson's prime-tuples conjecture](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/A5DC3C2406DD308EB03A7F796EEA8F30/S1446788715000427a.pdf/factors_of_carmichael_numbers_and_a_weak_ktuples_conjecture.pdf#page=2), the price on actual zero branches is unbounded. Set δ=210, let k>δ with k≡1 mod δ, and choose a positive multiple a of δ larger than k. Use the six half-gaps
```
(a, a+k, a, a+δ, a+δ−k, a+δ).
```
At depth two the outside centered screens are exactly {0}, the inside screens are both the odd integers from 1 through k, and the two actual inside heights equal k−δ. The outer arm screens at depth three still admit all these odd values. At depth four their range is 2k−δ with odd parity, so they still admit those values. The depth-five final screen is even up to 2k−δ. These assertions follow from the cap-one gcd in every window spanning k and δ (gcd(k,δ)=1), the indicated ranges, and the binary Pascal stencil. The center depth-three screen contains zero. All nonzero cross-differences on the zero branch survive the final screen, giving exactly (k+1)/2 tags.

For the prime step, take the seven offsets which are successive doubled partial sums of the half-gaps (including zero). Modulo each of 2,3,5,7 they lie in {0,2k}; for 2 this is one residue, and for the other primes it omits a residue. For every larger prime seven offsets cannot cover the modulus, so the forms are admissible. To make them genuinely consecutive, for each intervening offset not on the list choose its own distinct prime larger than the whole span and force that translate to be divisible by it, by CRT. None of the desired forms vanishes modulo any of these new primes, because their offsets differ by less than the prime. On the resulting progression the desired linear forms remain admissible at the other moduli as well. Dickson would produce infinitely many prime tuples on this progression, with every intervening number composite once the translate is sufficiently large. No unconditional unboundedness is inferred from the conditional family or the verified finite sample.

Extended depth-two replay:

```js
console.log((()=>{
const N=50_000_000, mark=new Uint8Array(N), P=[];
for(let j=2;j<N;j++)if(!mark[j]){if(j>2)P.push(j);for(let k=j*j;k<N;k+=j)mark[k]=1;}
const z=P.slice(1).map((p,i)=>(p-P[i])/2),gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function S(t,i){
 let m=z[i],M=m,g=0,q=0;
 for(let u=0;u<=t;u++){let x=z[i+u];m=Math.min(m,x);M=Math.max(M,x);g=gcd(g,x-z[i]);if((u&t)===u)q^=x;}
 if(!g)return [0];let A=[];for(let v=q&(g&-g)?g:0;v<=M-m;v+=2*g)A.push(v);return A;
}
const stats={},ex={},actual={},ax={};
for(let t=2;t<=2;t++)for(let i=0;i+3+t<z.length;i++){
 const A=S(t,i),D=S(t,i+3);if(A.length!==1||D.length!==1||A[0]!==D[0])continue;
 const c=A[0],u=new Set(S(t,i+2)),L=new Set(S(t+1,i)),R=new Set(S(t+1,i+2)),LL=new Set(S(t+2,i)),RR=new Set(S(t+2,i+1));
 if(S(t+1,i+1)[0]!==0)continue;
 const F=S(t+3,i);if(F[0]!==0)continue;
 const V=[...new Set(S(t,i+1).filter(x=>u.has(x)&&L.has(Math.abs(x-c))&&R.has(Math.abs(x-c))&&LL.has(Math.abs(x-c))&&RR.has(Math.abs(x-c))).map(x=>Math.abs(x-c)))].sort((a,b)=>a-b);
 if(!V.length)continue;
 const stride=F[1]??1,cap=F.at(-1),bins=new Map();
 for(let x of V){let r=x%stride; if(!bins.has(r))bins.set(r,[]);bins.get(r).push(x);}
 let chi=0;for(let A of bins.values())for(let a=0,b=0;b<A.length;b++){while(A[b]-A[a]>cap)a++;chi=Math.max(chi,b-a+1);}
 stats[chi]=(stats[chi]??0)+1;
 const f=(j)=>Math.abs(Math.abs(z[j]-z[j+1])-Math.abs(z[j+1]-z[j+2]));
 if(f(i+1)===f(i+2)){actual[chi]=(actual[chi]??0)+1;if(!ax[chi])ax[chi]={t,P:P.slice(i,i+t+5),c,V,F,height:f(i+1)};}
 if(!ex[chi]|| (chi===1&&V.length>ex[chi].V.length))ex[chi]={t,P:P.slice(i,i+t+5),c,V,F};
}
return {stats,ex,actual,ax};
})());
```
