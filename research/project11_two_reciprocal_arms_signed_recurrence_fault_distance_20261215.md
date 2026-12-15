# Fault distance of two normalized reciprocal arms

[Certified two-arm prolongation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5fc7aa58aba70452966034e3da0850f9be41d2a8/sources/project11-certified-ferrers-pivot-two-armed-read-20261215.md) gives a noiseless coverage threshold. Here the separately faultable symbols are the *normalized reciprocal coefficients*, before nonlinear inversion to the head. Let P have degree n≥1 with both endpoints nonzero; allow arbitrary internal slots (including zero). Read the first a coefficients of 1/P(t) and the first b coefficients of 1/P*(t), where P*(t)=t^n P(1/t). All claims are local and over a field.

## A common signed recurrence

On the line of signed indices use the coefficients of 1/P at zero at indices j≥0, and minus the coefficients of its expansion at infinity at indices j≤−n. The latter, indexed backwards from −n, are minus the coefficients of 1/P*. The intervening n−1 entries are structurally zero. Call this two-way sequence s_P. Multiplying by P annihilates s_P: the expansions at zero and infinity independently multiply to 1, so their difference multiplies to zero coefficientwise. For two distinct candidate heads P,Q, the difference s_P−s_Q is nonzero and is annihilated by PQ. It cannot have 2n consecutive zeros, since both endpoints of PQ are units and the order-2n recurrence propagates zeros in both directions.

The observed interval is I=[−n−b+1,a−1]; counting the known zeros in its interior does not increase Hamming distance. Partition into blocks of 2n to get distance at least floor((a+b+n−1)/(2n)). Also the distance is at least one when a+b≥n+1 (invert each arm), and at least the number of arms of length at least n+1 (each such arm alone distinguishes the heads).

## Sharp odd-characteristic witnesses

For odd characteristic compare P=t^n+1 and Q=t^n−1. The disagreement support on the *whole signed line* is the residue class 0 modulo 2n: at zero, differ only in even multiples of n; at infinity, differ at −2n,−4n,… . Instead compare P=1+t^n and Q=1−t^n to get the class n modulo 2n. Thus d is at most the smaller number of integers of those two residues in I. This is at most one greater than the recurrence lower bound and is explicitly computable.

Consequences:
* For a=b=n+1, in odd characteristic d=2. You can detect one unknown wrong read or recover from one erasure, but you cannot promise to correct even one unknown wrong read. This contrasts with head-slot overlap: inversions remove the reciprocal convolution but do not preserve Hamming distance.
* For a=b=2nt, t≥1, in odd characteristic d=2t exactly. Thus the sharp long-arm distance is (a+b)/(2n)+O(1), not on the scale of the number of duplicated head slots.
* For odd characteristic, 1≤a,b≤n+1 and a+b≥n+1, d=1 unless both arms are complete: flip the endpoint not covered by a partial arm using one of the sign witnesses. If a+b<n+1, there are indistinguishable heads.
* For a particular allowed bank of head polynomials, a universal sufficient error/erasure promise is 2e+f below the lower bound; the sign upper bounds need the displayed sparse heads to be allowed. In characteristic two the recurrence bound still holds, but the sign upper bound does not apply.

**Source boundary.** The normalized reciprocals here have had the known anchor removed. Multiplication by a nonconstant anchor may change Hamming support if a fault arrives *before* that removal. The model applies literally to the original quotient symbols up to shift/scaling if the two normalized base units are constant, for example with a monomial base head if supplied. No spare degree, raw noise model, or selected head is asserted for the release. This differs from the [adaptive named-phase fault model](https://github.com/eliottcassidy2000/math/blob/59310b73408b1054b7d125bcd92ffae976cd8c11/research/project11_named_phase_adaptive_erasure_rank3_exact_price.md), whose read functionals are known linear phase evaluations.

Replay: 90,211 unordered head pairs in degrees up to 6 over F₂, up to 4 over F₃, and up to 3 over F₅; 3,116 length comparisons. The general statements use the recurrence, not these checks.

```js
function inv(P,len,p){
 const norm=x=>((x%p)+p)%p;let u=1;while(norm(u*P[0])!==1)u++;
 const a=[];for(let j=0;j<len;j++){let v=+(j===0);for(let i=1;i<=j&&i<P.length;i++)v-=P[i]*a[j-i];a.push(norm(u*v));}return a;
}
function chk(p,n){
 const bank=[];let pair=0,bounds=0,L=4*n+3;
 for(let i=0;i<p**(n+1);i++){let z=i,P=[];for(let j=0;j<=n;j++){P.push(z%p);z=Math.floor(z/p);}if(P[0]&&P[n])bank.push([inv(P,L,p),inv(P.slice().reverse(),L,p)]);}
 const min=Array.from({length:L},()=>Array(L).fill(Infinity));
 const pref=(A,B)=>{let d=0;return A.map((x,j)=>d+= +(x!==B[j]));};
 for(let i=0;i<bank.length;i++)for(let j=0;j<i;j++){
  pair++;const a=pref(bank[i][0],bank[j][0]),b=pref(bank[i][1],bank[j][1]);
  for(let u=0;u<L;u++)for(let v=0;v<L;v++)min[u][v]=Math.min(min[u][v],a[u]+b[v]);
 }
 for(let a=1;a<=L;a++)for(let b=1;b<=L;b++){
  const low=Math.max(Math.floor((a+b+n-1)/(2*n)),+(a>=n+1)+ +(b>=n+1),+(a+b>=n+1));
  const count=r=>Math.floor((a-1-r)/(2*n))-Math.floor((-n-b-r)/(2*n));
  const high=Math.min(count(0),count(n));
  const d=min[a-1][b-1];if(d<low || (p>2&&d>high))throw Error([p,n,a,b,d,low,high]);
  if(p>2&&a===b&&(a===n+1||a%(2*n)===0)&&d!==(a===n+1?2:a/n))throw Error('exact');
  bounds++;
 }
 return [pair,bounds];
}
let pairs=0,bounds=0;for(const [p,m] of [[2,6],[3,4],[5,3]])for(let n=1;n<=m;n++){if(p===2&&n===1)continue;const [u,v]=chk(p,n);pairs+=u;bounds+=v;}console.log({pairs,bounds});
```
