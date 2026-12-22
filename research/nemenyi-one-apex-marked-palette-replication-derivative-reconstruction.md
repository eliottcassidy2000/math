# Marked palette replication derivative reconstructs every strong one-apex staircase

2026-12-22. Cauchy's [uniform-stretch twins](https://github.com/eliottcassidy2000/math/commit/bdab736538061eb75283490d3f2a354b6c4d360d) prove that even the full all-scale Hamilton/palette signatures do not reconstruct a one-apex tournament. Here is an exact local repair: retaining the response to duplicating a *named spine site* is sufficient at every order, using the palette count alone. The first eight robust twin pairs can all be separated by one fixed marked original position, even after arbitrary uniform stretching.

## 1. The local difference formula

For a binary strong word b=b_1...b_m (starts 1, ends 0) write p,z for its numbers of ones and zeros. Its unordered two-transitive-shore palette count is

    F(b)=2^p+sum_{i:b_i=0} 2^{h_i},

where h_i=#zeros strictly before i + #ones after i. Define at every position j (whether zero or one!)

    P_j=2^p+sum_{i<j:b_i=0}2^{h_i},
    t_j=#zeros before j + #ones at or after j.

Then h_j=t_j if b_j=0. Let D_j=F(b with an extra copy of b_j immediately beside it)-F(b). Appending another copy of a 1 doubles the no-zero term and all earlier zero contributions, giving D_j=P_j. Appending another copy of a 0 keeps earlier zero contributions, doubles later ones, and adds the copy term at exponent t_j+1. Hence

    D_j = P_j                         if b_j=1,
    D_j = F-P_j+2^{t_j}               if b_j=0.

The state moves are exactly

    b_j=1: (P,t) -> (P,t-1);
    b_j=0: (P,t) -> (P+2^t,t+1).

The derivative is constant through each literal zero or one run, and multiplying a single site to k copies instead of two multiplies D_j by 2^{k-1}-1. The first and last marks read 2^p and 2^z respectively for a strong word.

## 2. Reconstruction theorem

**Theorem.** The scalar F and the vector (D_1,...,D_m) determine the entire strong word, without a prior knowledge of p or z.

Proof. p=log2 D_1, with P_1=2^p and t_1=p. Suppose different words b,c share this data, and let j be their first unequal position, with b_j=1,c_j=0. Their states agree before j; write P,t for that common state. Equal marked derivative forces 2P=F+2^t. Following k>=1 positions at which b continues with ones and c with zeros, their states are

    b: (P,t-k),
    c: (P+2^t(2^k-1),t+k).

At the next position the possible derivative values of b are P (a one) or P-2^t+2^{t-k}<P (a zero). For c the options are P+2^t(2^k-1)>P (a one) or P (a zero). Thus equality of the next derivative forces the same opposite pair again. Inductively both words would continue in these opposite constant runs to the end. They have the same length and p and both end in zero, so this is impossible. A candidate bit outside the legal remaining counts is simply unavailable and does not create an exception. Therefore no first difference exists.

This is constructive: scan the known derivative vector with the state above. If both bits predict the same read, the ambiguous constant plateau is resolved by the first later derivative unequal to it: a smaller read means the one lane must have been used; a larger read means the zero lane. If the plateau reaches the end, the remaining counts or strong terminal zero select its lane. The usual forced-bit updates then continue. This establishes uniqueness without H, anonymous scores, or the full inversion polynomial.

Another exact observation: Q_j=2P_j-F-2^{t_j} strictly increases at every step. A one adds 2^{t_j-1}, and a zero adds 2^{t_j}. Hence the two possible next derivative predictions coincide at at most ONE position along any actual word. This gives an even simpler linear scan with at most one binary ambiguity; no exponential search for the inverse.

## 3. Uniform-scale alias bank, one fixed marked read

For b first uniformly stretched to blocks of length k, let X=2^k. Set

    F_k=X^p+(X-1)Z(X),
    P_{j,k}=X^p+(X-1) sum_{i<j:b_i=0} X^{h_i}.

Then duplicating a single literal site at *any position inside original block j* gives

    D_{j,k}=P_{j,k}                 if b_j=1,
    D_{j,k}=F_k-P_{j,k}+X^{t_j}     if b_j=0.

Indeed at the first position of the block the physical height is kt_j, and the response is constant throughout that expanded run. In particular the response difference between two fixed words is an integer polynomial in X. Enumerating the complete length-17 strong signature bank gives the eight pairs below. At each of the following eight original positions, the marked read separates EVERY pair for EVERY positive integer k:

       4,5,6,7,11,12,13,14.

The shifted polynomials in (X-2) have all coefficients of one sign with nonzero constant in all the relevant cases except two. Those exceptions are +/-X^8(X-1)(X-3) at site 7 of the first pair and site 11 of the third pair. They have no root at integer powers X=2^k. Thus the integer scale is actually used, not just a numerical finite scan. Sites 4,5,6,12,13,14 work for every real X>=2, while the exceptional crossing at 3 is visible at sites 7 and 11. The other nine sites fail for some pair already at k=1. Consequently these eight are precisely the set of universally separating single original marks for this first robust alias bank.

## 4. Executable replay

~~~js
function f(s){let p=0;for(let x of s)if(x==="1")p++;let y=2**p,h=p;for(let x of s){if(x==="0"){y+=2**h;h++}else h--}return y}
function reads(s){let p=[...s].filter(x=>x==="1").length,P=2**p,h=p,F=f(s);return [...s].map(x=>{if(x==="1"){h--;return P}let d=F-P+2**h;P+=2**h;h++;return d})}
function sig(s){let n=s.length,p=0,z=0,o=0,I=new Int16Array(n),F=new Int16Array(n);for(let i=0;i<n;i++)p+=s[i]==='1';o=p;for(let i=0;i<n;i++){if(s[i]==='1')o--;else{F[z+o]++;z++;for(let j=0;j<i;j++)if(s[j]==='1')I[i-j]++}}return [p,[...I].join(','),[...F].join(',')].join('|')}
function polys(s){let n=s.length,p=[...s].filter(x=>x==="1").length,P=Array(n+2).fill(0),Z=P.slice(),h=p;P[p]=1;for(let x of s){if(x==="0"){Z[h+1]++;Z[h]--;h++}else h--}let F=P.map((x,i)=>x+Z[i]);h=p;return [...s].map(x=>{if(x==="1"){h--;return P.slice()}let d=F.map((v,i)=>v-P[i]);d[h]++;P[h+1]++;P[h]--;h++;return d})}
function bin(n,k){let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return a}
let checks=0,pairs=[];
for(let m=2;m<=17;m++){
 let seen=new Set(),S=new Map();
 for(let j=0;j<2**(m-2);j++){
  let b=m===2?"10":"1"+j.toString(2).padStart(m-2,"0")+"0";
  const F=f(b),D=reads(b),key=[F,...D].join(",");
  if(seen.has(key))throw Error("marked alias");seen.add(key);
  for(let i=0;i<m;i++){if(f(b.slice(0,i)+b[i]+b.slice(i))-F!==D[i])throw Error("bad derivative");checks++}
  const sk=sig(b);if(S.has(sk)){const u=S.get(sk), rc=[...u].reverse().map(x=>x==='0'?'1':'0').join('');if(b!==rc){if(m!==17)throw Error("earlier robust twin");pairs.push([u,b])}}else S.set(sk,b)
 }
}
if(checks!==1048576||pairs.length!==8)throw Error("census");
let good=[];
for(let i=0;i<17;i++){
 let ok=true;
 for(let [u,v] of pairs){
  let a=polys(u)[i],b=polys(v)[i],d=a.map((x,j)=>x-b[j]);
  let S=d.map((_,k)=>d.reduce((s,x,j)=>s+(j>=k?x*bin(j,k)*2**(j-k):0),0));
  if(S[0]===0){ok=false;break}
  if(S.every(x=>x*Math.sign(S[0])>=0))continue;
  let coeff=d.map((x,j)=>x?j:-1).filter(j=>j>=0);
  let exceptional=coeff.join(",")==="8,9,10"&&Math.abs(d[10])===1&&d[9]===-4*d[10]&&d[8]===3*d[10];
  if(!exceptional)throw Error("unproved phase");
 }
 if(ok)good.push(i+1)
}
if(good.join(",")!=="4,5,6,7,11,12,13,14")throw Error("marked bank");
console.log({checks,pairs,good});
~~~

All 1,048,576 marked-duplicate formula checks on strong words of lengths 2–17 were run; the polynomial checks use the exact coefficient arrays. This is supplementary finite evidence; Sections 1–2 are uniform proofs.

## 5. Archive splices

- [November single-site absolute Chan–Pak interaction inverse](https://github.com/eliottcassidy2000/math/commit/44085e7099073c0bf7e46dee2c3f38a3a92d0f30) studies flipping one literal seam and the resulting H gap, whose absolute small-gap capacity is sparse. Here a different operation, physical duplication at one seam, gives a complete image for reconstructing the word using F. The uniform H-gap obstruction is not contradicted.
- In [THM-5139 switching endpoint parity derivative](https://github.com/eliottcassidy2000/math/commit/ae904975abbc3e14bd7524c3d58f97d1f201f95d), keeping the derivative rather than only the outcome reveals a whole affine class coordinate. Our marked palette derivative is integer-valued and nonlinear, with a one-crossing monotonicity law Q rather than an F2 Hessian.
- The [November THM-4881 ribbon root-response sets and lattice invariant](https://github.com/eliottcassidy2000/math/commit/8442bd63aa7e1626a11e40c86abba4fd61d2ff14) differentiates a scalar count from the marked reachable response. Here the two-clock local state P,t carries enough to remove all scalar-uniform aliases, even though the full unmarked all-scale response is insufficient.

This is an exact one-apex reconstruction method under a named physical operation, not an attainable-value theorem for general tournaments or a proof of Chan–Pak.
