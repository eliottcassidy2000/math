# Changing all three coefficient roles: one candidate on each binary rail

2026-12-12. In contrast with [varying only the signed defect](https://github.com/eliottcassidy2000/math/blob/f7563574cfa2cc12006dbe20164dceba210d71f6/05-knowledge/results/riemann_binary_cube_clock_signed_defect_gap_and_34_decimal_residues_20261212.md), change the three occurrences of 3 together. Compare the earlier [fixed-parameter finiteness](https://github.com/eliottcassidy2000/math/commit/2f02ffadb66bf1e44a48156bc84185ba08240bf8).

For odd c≥3 consider
```
2^(cX+1) = (cX+1)^Y + c·2^X,   X,Y positive.
```
**There is at most one candidate for each pair (c,a)**, where a=v₂(cX+1), and only odd a with 2^a<c a are possible. The explicit tests below prove that for **every odd c≤10,001** the only solution is c=X=Y=3. This includes the entire prime quartet 101,103,107,109. The finite test is a certificate over all X,Y for those c, not a search capped in X or Y.

## The single-lattice-point strip

As before X=aY and X,a,Y are odd. Set N=2^(ca), A=ca, b=(cX+1)/2^a, h=cX+1−N. Removing 2^X rewrites the equation as
```
(1+h/N)^Y = 2 − c/2^((c−1)X).
```
For c≥3 and X≥1 the right side is strictly between 1 and 2, so h>0. If h≥A then Yh/N≥(N+h−1)/N>1; Bernoulli makes the left side exceed 2. Hence 0<h<A. Since h is a multiple of 2^a, we obtain 2^a<A. Finally Y=(N+h−1)/A lies in an open interval of length exactly one, so the sole candidate is
```
Y = floor((N−1)/A)+1,
X = aY,
h = AY+1−N.
```
If h is an excluded endpoint the rail is empty. Check parity, the exact valuation, and b≡−c mod 8 before any comparison of powers.

## The continuous obstruction and the prime rails

For a candidate with Y≥2,
```
h(2N−h)/(2AN) ≤ Y log(1+h/N) ≤ h(N+h−1)/(AN)
log 2 − c/N < log(2 − c/2^((c−1)X)) < log 2.
```
The first line follows from z−z²/2≤log(1+z)≤z and Y=(N+h−1)/A. The second uses (c−1)X≥ca and −log(1−z)≤2z for z≤1/2. Thus the discrete displacement h/(ca) has to match log 2 within an exponentially small tolerance, not merely match a residue.

If c is prime, Fermat gives h≡1−2^a mod c, so h=k c−(2^a−1) for odd k<2a. This makes the governing real approximation explicit:
```
k/a − (2^a−1)/(ca) ≈ log 2 .
```
For fixed a, increasing prime c cannot yield infinitely many solutions: only finitely many k occur, the error tends to zero, and log 2 is irrational. The finite comparison below does not rely on that irrationality theorem. It treats composite slopes equally.

For prime c≥5, the a=1 rail is always excluded: h=c−1, so the lower log bound is at least (4/5)(1−1/16)=3/4>log 2. The a=3 rail is also always excluded: h=k c−7 with k=1 or 3. If c≥11, then k=1 is below the target (upper bound <1/2) and k=3 is above it (lower bound >3/4), using N=2^(3c). The small c=5,7 fail by the same explicit candidate tests. In particular any prime-slope solution beyond three would require a≥5.

## Replay of the finite range

The comparison uses only integer arithmetic, with log 2 bracketed by truncating the positive series 2·Σ_(j≥0)3^(−2j−1)/(2j+1). The tail after 25 terms is below 3·3^−51. For Y≤32 direct powers are small enough; every other candidate is rejected by disjoint rational intervals. At c≤109 there are 35 valuation-legal candidates and 9 surviving modulo eight; at c≤10,001 those counts are 2,451 and 621. None remains inconclusive.
```js
const ok=b=>{if(!b)throw Error("failed")};
const lo=6931471805599453094n,hi=lo+1n,K=10n**19n;
function bracket(){
 let s=0n,q=1n;
 for(let j=0;j<25;j++){
  const d=BigInt(2*j+1)*3n**BigInt(2*j+1);
  s=s*d+2n*q;q*=d;
 }
 const r=3n**51n;
 ok(s*K>lo*q);
 ok((s*r+3n*q)*K<hi*q*r);
}
function checkCap(cap){
 const survivors=[],solutions=[];
 let candidates=0, residue=0;
 for(let C=3;C<=cap;C+=2){
  const c=BigInt(C);
  for(let a=1n;(1n<<a)<c*a;a+=2n){
   const A=c*a,N=1n<<A,Y=(N-1n)/A+1n,X=a*Y,h=c*X+1n-N;
   if(h<=0n||h>=A||!(Y&1n)||((N+h)%(1n<<(a+1n)))!==(1n<<a))continue;
   candidates++;
   const b=(N+h)>>a;
   if((b+c)%8n)continue;
   residue++;
   if(Y<=32n){
     if(b**Y+c===(1n<<((c-1n)*X+1n)))solutions.push([C,String(X),String(Y)]);
     continue;
   }
   // lower log power ≥ h(2N−h)/(2AN); upper ≤ h(N+h−1)/(AN).
   // log target in (lo/K−c/N, hi/K).
   if(h*(2n*N-h)*K >= 2n*A*N*hi) continue;
   if(h*(N+h-1n)*K <= lo*A*N-c*A*K)continue;
   survivors.push([C,String(a),String(h),String(Y)]);
  }
 }
 return {cap,candidates,residue,survivors,solutions};
}

bracket();
for(const cap of [109,10001]){
 const r=checkCap(cap);
 ok(!r.survivors.length && JSON.stringify(r.solutions)===JSON.stringify([[3,"3","3"]]));
 console.log(r);
}
```

The exact pair of densities here is a small model for transporting a marked numerical invariant: local valuation identifies a discrete rail, while the real size decides the unique allowed displacement. It is not a construction of an absolute shtuka, nor a solution for arbitrary unbounded c.
