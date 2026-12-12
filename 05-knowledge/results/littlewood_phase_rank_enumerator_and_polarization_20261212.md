# The phase-check rank distribution and its polarization law

[Digit reversal maximizes the number of checks](https://github.com/eliottcassidy2000/math/commit/dce457db03b82e26e967a42356786c59a203a431) available at every observation budget. What does an unplanned or partially constrained choice of slots get instead? The same stack decoder gives **the full size-by-rank enumerator**, including heterogeneous independent slot weights. Its mean under Bernoulli sampling has an exact connection to polarization, not just an asymptotic analogy.

Use the signed difference phase code C(N,k)=ker(S−1)^k, with cyclic length N=p^m and characteristic p. For observed slots A write r(A)=|A|−dim(projection of C onto A). In the flat-row-84 parity phase (p,N,k)=(2,128,85), a uniformly random 48-slot mask gives:
 
| Quantity | Exact count or numerical value |
|---|---:|
| All masks | 434,033,831,785,996,446,590,578,979,888,886,600 |
| Masks giving no checks | 225,037,013,432,799,956,856,424,778,195,533,824 |
| Masks giving the maximum 15 checks | 200 |
| Mean independent checks | 0.611022624654 |
| False acceptance on independent fair bits | 0.728881529484 |
| False acceptance with the digit-reversal mask | 2^(-15) |

Thus choosing 48 slots at random is not a substitute for choosing them structurally. Under this uniform-value null, it accepts about 23,884 times as often. None of these probabilities models the distribution of prime gaps; the 73-wheel [physical exclusion](https://github.com/eliottcassidy2000/math/commit/953a6a1245ec98a1dcc830ce4b5308940c8d4a6e) is a separate constraint.

## Exact two-weight transfer

Give each slot an unmarked weight U_i and a marked weight V_i. The target is the sum over masks of their product weight times y^r(A). Setting (U_i,V_i)=(1,x) counts masks by size and number of checks. Setting (1−ρ_i,ρ_i) models independently available sites at rates ρ_i, so y=1/q gives false acceptance if each observed value is independently uniform over F_q. Weighted forbidden or compulsory sites can be represented by a zero weight.

At length N=pL set k=aL+b. In a stack of p sites let W_j be the coefficient of z^j in the product of (U_i+z V_i) for those sites. Replace the stack by a single slot with weights
```
U' = sum_(j≤a) W_j,
V' = sum_(j≥a+1) W_j y^(j−a−1).
```
Recurse to length L and order b. At order zero return the product of U_i+yV_i; at full order return the product of U_i+V_i. This requires O(pN) ring operations by small polynomial products (the size of exact coefficients is a separate cost).

To prove the transfer, condition on the number j marked in each stack. Up to a marks leave its leading coefficient free and contribute no local checks. At least a+1 marks pin that coefficient; j−a−1 further marks give independent local checks. These local constraints are independent across stacks. The rank of all remaining conditions is exactly the smaller-code check rank on the pinned coefficient mask. Summing over the stack patterns gives the weight formula. This is the generating-function extension of the [prime-palette stack decoder](https://github.com/eliottcassidy2000/math/commit/50f73a234432d35a892ad321716223b33132efb0). In particular, fixing the x-degree gives the full distribution at a uniformly random fixed budget, and the coefficient at maximal rank counts every optimal mask.

## A polarization profile for the mean

For identical Bernoulli slot activation ρ, put B_h(z)=Pr(Binomial(p,z)≥h), h=1,...,p. These functions sum to pz. For each m-digit string j, form X_j by starting at ρ and applying B_(d+1) for the successive base-p digits d of j, most significant first. Then
```
E[r(A)] = sum_(j=k)^(N−1) X_j.
```
Indeed for the first digit a of k, the expected number of *local* checks is L times the sum of B_h(ρ) over h≥a+2; this matches the full digit blocks above a, because the mean of all continuations of a digit is its current X. In block a the child mask consists of independent Bernoulli(B_(a+1)(ρ)) marks and the smaller recursion applies. Blocks below a contribute zero. The endpoint codes give the same formula.

For p=2 the two functions are 2z−z² and z², exactly the success-probability transforms of the [binary erasure polarization kernel](https://arxiv.org/abs/0807.3917). There is a continuum version for every p. For uniform u in [0,1) let X_m(u) follow its first m base-p digits. This is a bounded martingale with mean ρ. Its limit is 0 or 1: on any compact subinterval of (0,1) the conditional variance of one step is bounded below, since B_p(z)=z^p differs from z. The expected squared increments tend to zero by boundedness in L², so the probability of visiting that subinterval tends to zero. Let G_ρ be the measurable set where the limit is one. Conditional expectation on a digit cell is X_m, not just an approximation. Consequently the finite mean already satisfies
```
E[r(A)]/N = Lebesgue measure of G_ρ ∩ [k/N,1].
```
The rank-density profile as k/N tends to α is therefore a 1-Lipschitz function of α with derivative −1 on G_ρ and 0 off it, almost everywhere. For 0<ρ<1, every nonempty open interval meets both sets in positive measure: it contains a digit cell, and its finite transform lies strictly between zero and one. This is a law for the check rank under an independent random mask, not an assumption of independent check equations.

## Exact replay

For small lengths the script enumerates 1,122,876 mask/order pairs and computes projection ranks by independent Gaussian elimination of the Pascal evaluation rows (the binomial sequences form a basis for C). The generating-function recursion then gives the exact length-128 statistics.

```js

function rankGF(p,N,k){
 const base=N+1, one=new Map([[0,1n]]),zero=new Map(),x=new Map([[1,1n]]);
 const sum=(a,b)=>{const c=new Map(a);for(const [j,z] of b)c.set(j,(c.get(j)||0n)+z);return c;};
 const mul=(a,b)=>{const c=new Map();for(const [i,x] of a)for(const [j,y] of b)c.set(i+j,(c.get(i+j)||0n)+x*y);return c;};
 const sh=(a,r)=>new Map([...a].map(([i,x])=>[i+r*base,x]));
 let L=one,H=x;
 for(let M=N;M>1;M/=p){
  const h=M/p,a=Math.floor(k/h);
  if(a===p){const A=sum(L,H);let B=one;for(let j=0;j<M;j++)B=mul(B,A);return B;}
  k%=h;
  let W=[one];
  for(let i=0;i<p;i++){
   const X=Array.from({length:W.length+1},()=>zero);
   for(let j=0;j<W.length;j++){X[j]=sum(X[j],mul(W[j],L));X[j+1]=sum(X[j+1],mul(W[j],H));} W=X;
  }
  L=zero;H=zero;for(let j=0;j<=p;j++){
   if(j<=a)L=sum(L,W[j]);else H=sum(H,sh(W[j],j-a-1));
  }
 }
 return sum(L,k?H:sh(H,1));
}

const mod=(a,p)=>(a%p+p)%p;
function pascal(p,N,k,mask){
 const piv=[];let r=0;
 const C=Array.from({length:N},(_,i)=>Array(i+1).fill(1));
 for(let i=2;i<N;i++)for(let j=1;j<i;j++)C[i][j]=mod(C[i-1][j]+C[i-1][j-1],p);
 for(let i=0;i<N;i++)if(mask>>i&1){
  let x=Array.from({length:k},(_,j)=>C[i][j]||0);
  for(let j=0;j<k;j++)if(x[j]){
   if(!piv[j]){let z=1;while(mod(x[j]*z,p)!==1)z++;piv[j]=x.map(v=>mod(v*z,p));r++;break;}
   let a=x[j];for(let u=j;u<k;u++)x[u]=mod(x[u]-a*piv[j][u],p);
  }
 }
 return r;
}
let checks=0;
for(const [p,N] of [[2,2],[2,4],[2,8],[2,16],[3,3],[3,9],[5,5],[7,7]])for(let k=0;k<=N;k++){
 const a=rankGF(p,N,k),b=new Map();
 for(let m=0;m<1<<N;m++){
  const s=m.toString(2).replace(/0/g,"").length,r=s-pascal(p,N,k,m),z=s+(N+1)*r;
  b.set(z,(b.get(z)||0n)+1n);checks++;
 }
 if(a.size!==b.size||[...a].some(([key,v])=>v!==b.get(key)))throw Error([p,N,k]);
}
const G=rankGF(2,128,85),h=Array.from({length:44},(_,r)=>G.get(48+129*r)||0n);
let total=h.reduce((a,b)=>a+b),weighted=h.reduce((a,b,i)=>a+b*BigInt(i),0n),accept=h.reduce((a,b,i)=>a+(b<<BigInt(43-i)),0n);
const nz=h.flatMap((x,i)=>x?[[i,x.toString()]]:[]);
console.log({checks,total:String(total),zero:nz[0],optimal:nz.at(-1),mean:Number(weighted)/Number(total),accept:Number(accept)/Number(total)/2**43,acceptRatio:2**15*Number(accept)/Number(total)/2**43});
```
