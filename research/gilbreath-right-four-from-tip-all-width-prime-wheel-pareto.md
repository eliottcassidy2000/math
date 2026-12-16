# The right four-from-tip tape has an exact prime-wheel frontier

Fix dyadic P=2^d≥16 and positive integer half-gaps, with weak right-minus-left orientation and just one strict reversal at (P−4,3). The [integer optimum](https://github.com/eliottcassidy2000/math/blob/0dd6df1d12d432062f058a2147b9519dd3f74e97/research/gilbreath-weak-height-global-single-sign-quadratic.md) and the [admissible ramp](https://github.com/eliottcassidy2000/math/blob/ac64b4f87a8485df217f02a0cb5d6e7870df8c61/research/fermat-gilbreath-quadratic-ramp-prime-wheel-all-widths.md) give candidate shapes. In this chamber one can optimize over **every** tape and both costs.

Let H=(P−5)(P+2)/2. Costs below are in half-gap units; multiply by two for physical gaps.

* If d is even, the unique wheel-admissible Pareto point is **(H+P, P²−6)** (peak, span), and the tape is unique.
* If d is odd, there are exactly two Pareto tapes. Peak-first gives **(H+3P, 2P²+P−6)**. Span-first gives **(3H+P−1+c, 2P²+(c−2)P−18)**, where c=1 for d≡1 mod 4 and c=2 for d≡3 mod 4.

In particular the non-ramp parameters cannot lower the known ramp peak. The odd dyadic rungs have a genuine tradeoff, whereas the even ones do not.

## Proof: reduce the entire chamber to three parameters at the relevant costs

Use the integer-peak note's nonnegative Newton coefficients a,b,c_2,e, right anchor B, and inverse-row starts C_i with C_0≥1. Put r=P−5. A unit of a contributes C(r+2,3)+r²+4r to the peak (sum the shifts of z=(0,1,2,3,0) under r prefix integrations). A unit of any of c_2,e,B gives z_0≥1, so costs at least C(P−2,4). Both lower bounds exceed the candidate peak-first *span* (P²−6 for even d, 2P²+P−6 for odd d). The inequalities hold for r≥11 in the even case and r≥27 in the odd case, directly by the binomial expressions. These parameters cannot occur in a Pareto tape, since that tape must have either peak at most the peak-first candidate's peak, or span at most that candidate's span. In particular b≥1. For any inverse start other than C_0,C_1, the peak cost is at least C(P−1,2) and the span cost at least C(P,3) by prefix summation. With b≥1 the peak bound already exceeds the candidate peak H+3P; the span bound exceeds the candidate span in both ranges. Thus all needed candidates use only (b,t,c)=(b,C_1,C_0).

The first P−3 half-gaps are c+t i, i=0,…,P−4. The last three add b, b(P−2), bH to the same ramp. In particular the half-gap costs are
```
peak = bH + t(P−1) + c,
span = b(P²−P−12)/2 + tP(P−1)/2 + cP.
```
If t=0, admissibility on the arithmetic prefix requires each odd prime ≤P−2 to divide c. In particular 5 and a prime between P/2−1 and P−2 (Bertrand's postulate, distinct from 5) divide c. This contradicts c≤2P+1 throughout the candidate peak or span ranges. So t≥1.

For t=1 or 3, primes ≥11 cannot obstruct: the quadratic prefix uses at most (p+1)/2 residues and the three end exceptions do not exhaust the field. For p=3,5,7 the prefix already runs over a whole input period. The ordinary endpoint offsets are
```
f(k)=2ck+t k(k−1)          (0≤k≤P−3),
f(P−2)+2b,  f(P−1)+2b(P−1),  f(P)+2b(P−1+H).
```
These residue tests depend only on d mod 12. For even d, (1,1,1) passes, and it is coordinatewise smallest. For odd d the mod-3 test says: if t is zero mod 3 then c must be zero mod 3, and otherwise b must be zero mod 3. Indeed when t is nonzero mod 3 the first three indices in the last display have residues 0,1,2, with their offsets all translated by 2b (because P≡2 and H≡0); a nontrivial translate of the two-element quadratic image fills the missing residue on union. When t≡0, the linear prefix forces c≡0 and the remaining translated residue alone cannot fill the field.

The least cost with t≥3 is attained at (1,3,3), which passes 3,5,7. If t≥4, even c=1 cannot pay for the added ramp unit in either cost. If t=1 or 2 then b≥3. At t=1,b=3 the least allowed c is 1 or 2 by the displayed mod-5 and mod-7 test; t=2 or increasing b costs more than this even if c decreases to 1. These two candidates have opposite strict cost rankings. This proves the frontiers and the uniqueness at each cost.

## A checked prime search at P=16

The unique wheel optimum is peak **230**, span **500**, in ordinary units. Its endpoints are
```
0,2,6,12,20,30,42,56,72,90,110,132,156,182,212,270,500.
```
No start through 10^12 makes all 17 endpoints prime, even without requiring them to be consecutive. The wheel modulo 200560490130 has 2620800 allowed classes and 13067391 representatives above 137 through the cutoff. Extending the sieve through 137 leaves 40585 starts. Exactly one survives the first ten strong base-two tests, at 972397702541, but the next endpoint has factor 925447. Trial division independently confirms the first ten endpoints prime; the undeclared offset 26 is already prime too. The scan certifies rejection because a failed necessary prime test suffices; it does not treat a passing test as a primality certificate.

## Replay

```js
function cert(P,c,b=1,t=1){let pass=[];for(const p of [3,5,7]){let set=new Set;const E=k=>2*c*k+t*k*(k-1);
for(let k=0;k<p;k++)set.add(E(k)%p);
for(let [k,z] of [[P-2,1],[P-1,P-1],[P,P-1+(P-5)*(P+2)/2]])set.add((E(k)+2*b*z)%p);
if(set.size===p)pass.push(p);}return pass;}
for(let d=4;d<16;d++){
 const P=2**d;
 if(d%2===0){if(cert(P,1).length)throw Error("even");}
 else{
  if(cert(P,3,1,3).length)throw Error("odd peak");
  const c=d%4===1?1:2;
  if(cert(P,c,3,1).length||(c===2&&!cert(P,1,3,1).length))throw Error("odd span");
 }
}
function search(E,X){
 let A=[0],W=1;
 function legal(p){const T=Array(p).fill(true);for(const e of E)T[(p-e%p)%p]=false;return T;}
 const small=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(d=>n%d);
 for(const p of [2,3,5,7,11,13,17,19,23,29,31]){const nd=[],T=legal(p);for(const a of A)for(let c=0;c<p;c++){const b=a+c*W;if(T[b%p])nd.push(b);}W*=p;A=nd;}
 const Q=Array.from({length:106},(_,i)=>i+32).filter(small).map(p=>[p,legal(p)]);
 function pass(n){const B=BigInt(n);let h=B-1n,j=0;while(!(h&1n)){h>>=1n;j++;}let a=2n,x=1n;for(;h;h>>=1n){if(h&1n)x=x*a%B;a=a*a%B;}if(x===1n||x===B-1n)return true;for(let i=1;i<j;i++){x=x*x%B;if(x===B-1n)return true;}return false;}
 const passed=Array(E.length+1).fill(0);let rawCount=0,near=[];
 for(let a of A)for(let n=a;n<=X;n+=W){if(n<=137)continue;rawCount++;if(!Q.every(([p,T])=>T[n%p]))continue;passed[0]++;for(let j=0;j<E.length;j++){if(!pass(n+E[j]))break;passed[j+1]++;if(j+1===E.length)near.push(n);}}
 for(let n=2;n<=137;n++)if(E.every(e=>small(n+e)))near.push(n);
 return {X,nClass:A.length,W,rawCount,passed,near};
}
const E=[0,2,6,12,20,30,42,56,72,90,110,132,156,182,212,270,500];
const ans=search(E,1e12);
if(ans.nClass!==2620800||ans.rawCount!==13067391||ans.passed[0]!==40585||ans.passed[10]!==1||ans.passed[11]!==0||ans.near.length)throw Error("scan");
console.log(ans);
```

The frontier is exact for this weak comparison chamber, not a search over different sign placements. The endpoint screen is finite and does not establish what occurs at arbitrary starts or prove Gilbreath.
