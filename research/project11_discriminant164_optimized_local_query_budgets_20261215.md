# Optimal local unit checks for two synchronized C₈ genera

Compare the [one-class local budget at discriminant −260](https://github.com/eliottcassidy2000/math/commit/ea0aa708dfb6dee908219f04b67bebde19e3b0d3) and [the class-coset complement obstruction in discriminant −164](https://github.com/eliottcassidy2000/math/blob/626a86e653638f0ae848ab41c18dc4e490658aaa/research/project11_signed_class_coset_exact_complement_obstruction_20261215.md). We want to exclude a common determinant at most B (ambient index at most B²) for *all four classes* of one genus, by checking as few places as possible. As before the maps may differ and the Lean arithmetic charts are not these toy maps. Fix an initial forbidden prime set containing the ramified primes (the replay pre-forbids primes through 41).

Let P be split rational primes of odd class in C₈, and Q the inverse pair ±2. They have respective rational-prime densities α=1/4 and β=1/8 by the [signed class Chebotarev calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6eed693885f7077380eac90dfed0e871153298b4/sources/project11-synchronized-indices-ideal-class-sign-budget.md). Write p and q for their least primes not yet forbidden.

## Exact and finite

The smallest surviving common determinant for the odd genus is min(pq,p³). One odd-class factor needs a ±2 factor, since signs on the other even classes, 0 and 4, yield a fixed shift. Conversely one of each suffices; three odd factors also suffice, as can be checked up to signs from the two directions 1 and 3.

For the even genus it is min(p²q,p⁴). With no odd factors the signed sums lie in a single class mod 4; with exactly two odd factors, one ±2 factor is necessary and sufficient. Four odd factors suffice, by shifting the whole odd genus already given by the first three. These formulas allow repeated prime factors in the determinant. Inert factors contribute no class and never improve the minimum.

Thus an optimal query bank checks only prefixes of P and Q, excluding the initial forbidden set. It minimizes the sum of their two prefix lengths subject to p^h>B and p^a q>B, with (a,h)=(1,3) for odd and (2,4) for even. Querying more primes beyond both minima cannot improve these constraints. The finite replay scans one cutoff and finds the other by binary search. At B=1,000,000 the exact extra costs are **54** for odd and **3** for even.

## Asymptotically optimal scales

Put T=B^(1/(a+1)). Choosing both thresholds near T gives cost O(Li(T)). Conversely an optimal bank's cutoffs satisfy p,q=O(T) by their positive prime densities, and the product bound forces p,q≫T. On this compact scale, Chebotarev gives cost Li(T) times α(p/T)+β(q/T)+o(1), uniformly. Minimize αu+βv under u^a v≥1, giving u=(aβ/α)^(1/(a+1)), v=u^(−a). Because h>a+1 the single-species bound is eventually automatic. Taking least available primes above slightly enlarged thresholds gives the matching upper bound.

- **Odd genus:** p∼√(B/2), q∼√(2B), price **(1/(2√2)+o(1)) Li(√B)**.
- **Even genus:** p,q∼B^(1/3), price **(3/8+o(1)) Li(B^(1/3))**.

The genus requiring the higher common-index exponent is cheaper to rule out by selected local checks. This prices a cutoff certificate, not the size of a shared transporter.

## Exact replay
```js
function replay(){
function has(n,a,b,c){
 const D=4*a*c-b*b;for(let v=0;D*v*v<=4*a*n;v++){
  const z=4*a*n-D*v*v,w=Math.floor(Math.sqrt(z));
  if(w*w===z&&((w-b*v)%(2*a)===0||(-w-b*v)%(2*a)===0))return true;
 }return false;
}
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}

function primeTable(N){const mark=new Uint8Array(N+1),P=[],Q=[];for(let i=2;i<=N;i++)if(!mark[i]){if(i>41){if(has(i,3,2,14)||has(i,6,2,7))P.push(i);if(has(i,5,4,9))Q.push(i);}for(let j=i*i;j<=N;j+=i)mark[j]=1;}return [P,Q];}
function upper(A,t){let l=0,r=A.length;while(l<r){let m=(l+r)>>1;if(A[m]<=t)l=m+1;else r=m;}return l;}
function buy(B,P,Q,k,h){let out=null;for(let i=0;i<P.length;i++){
 const p=P[i];if(p**h<=B)continue;
 const j=upper(Q,Math.floor(B/(p**k)));if(j===Q.length)throw Error(B);
 if(!out||i+j<out.cost)out={cost:i+j,p,q:Q[j],oddReads:i,evenReads:j};
 if(i>=out.cost)break;
 }return out;}
const [P,Q]=primeTable(1010000);return [10000,100000,1000000].map(B=>({B,odd:buy(B,P,Q,1,3),even:buy(B,P,Q,2,4)}));
}
console.log(replay());
```
