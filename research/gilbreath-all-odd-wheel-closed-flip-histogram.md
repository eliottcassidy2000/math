# The exact zero-to-four flip histogram for every odd wheel

Steelman the separate [CRT triple census](https://github.com/eliottcassidy2000/math/blob/c6d05d895d9dbb6c08887beddbb3f17c26b2932d/research/gilbreath-wheel-three-flip-endpoint-census.md) and [ramified three-power formula](https://github.com/eliottcassidy2000/math/blob/2d4091f387dd9e2983c98b9f6d1c889e0813fb5c/research/gilbreath-wheel-ramified-three-power-four-flip-count.md) by retaining the equality pattern rather than enumerating any endpoint. This gives a closed formula for every factorization, including exceptional mixtures of 3, 5, and 7.

For a factor q=p^a, let A count endpoints (S,Q) of ordered triples, allowing repetition. Among these, let C count endpoints whose triples are all constant, and P count the endpoints that admit a nonconstant triple but no triple with three distinct phases. Let c,b be the numbers in those two classes that also satisfy the singleton equation Q=S². In particular C and P disjointly describe all admissible endpoints that lack a distinct triple. All unshown c,b,C,P in the following table are zero.
 
| Factor q | A | C | P | c | b |
|---|---:|---:|---:|---:|---:|
| 3 | 8 | 1 | 6 | 1 | 2 |
| 9 | 69 | 0 | 3 | 0 | 2 |
| 3^a, a≥3 | q² − 3^(2a−2) − 3^(a−1)(3^(a−1)−1)/2 | 0 | 0 | 0 | 0 |
| 5 | 25 | 5 | 10 | 1 | 4 |
| 7 | 49 | 0 | 21 | 0 | 6 |
| inert p≥11, a=1 | p² | p | 0 | 1 | 0 |
| inert p≥5, a≥2 | q² − q Σ_{odd v<a} φ(p^(a−v)) | 0 | 0 | 0 | 0 |
| remaining split factors | q² | 0 | 0 | 0 | 0 |

Here inert means p≡2 mod 3 and split means p≡1 mod 3. Take products of the linear polynomials, keeping only their constant and linear coefficients:
```
F = [1+z]_{sum} ∏_i (C_i + P_i z)
G = [1+z]_{sum} ∏_i (c_i + b_i z)
A_total = ∏_i A_i
H4 = D² − A_total + F − G
```
The notation means simply add the coefficients of z^0 and z^1, not the coefficient of their product. Thus one can compute F and G by length-two convolution. Define
```
M = ∏_(p^a || D) [1 + (1/2) Σ_{0≤2t<a} φ(p^(a−2t))]
ε = 1 if D is not squarefree; 0 otherwise
H0 = 1
H1 = D−1
H2 = D (M−2+ε) + 1−ε
H3 = D² − H4 − D − H2.
```
For every odd D≥11 these are the exact numbers of endpoints whose cheapest full-period reset uses 0,1,2,3,4 flips. The existence of four-flip resets is the [previous four-flip theorem](https://github.com/eliottcassidy2000/each-problem/blob/798182b4386329ce31d676a7c78a1ec3/gilbreath/odd-wheel-one-period-four-sign-reset.md).

## Why only four local numbers are needed for the gluing

For a locally admissible target, a fully distinct local triple enforces distinctness globally. If there are two factors of type P, each has a triple with exactly one equal pair, and the pair can be permuted to any one of the three pairs. Choose different pairs at the two factors, so no pair remains equal globally. Conversely, with at most one P and every other factor of type C, there is a common equal pair (or all entries coincide). This proves that F counts exactly the admissible targets with no distinct global triple. The same argument with the local singleton restriction counts G, since the singleton equation is local and always admits the repeated triple (S,0,0). Any proper two-flip solution extends to a distinct three-phase word by adding the zero phase. This proves H4.

A pair of distinct phases exists precisely when Δ=2Q−S² has a nonzero square root: if its square root is δ, use (S±δ)/2. At p^a the square residues consisting of 0 and the even-valuation classes sum to the stated factor in M. Zero admits a nonzero square root mod D exactly when some a≥2. Thus there are D(M−1+ε) endpoints with such a pair. Exactly D−1+ε of those are singleton endpoints including the zero endpoint when ε=1. Subtracting proves H2. Note that square roots may be zero locally and nevertheless nonzero globally.

## Local census proof

At q=3, the two nonzero S residues each give three P endpoints modulo 3 (a repeated residue and one different residue); S=0 gives C for Q=0, no triple for Q=1, and three distinct positions for Q=2. Its singleton counts follow by substitution. For q=9 and higher, use the [ramified lifting proof](https://github.com/eliottcassidy2000/math/blob/2d4091f387dd9e2983c98b9f6d1c889e0813fb5c/research/gilbreath-wheel-ramified-three-power-four-flip-count.md). The number with no triple even allowing equality is exactly 3^(2a−2)+3^(a−1)(3^(a−1)−1)/2. At q=9 the exceptional good C_norm=3 chart has one target for each of the three S divisible by 3. In centered coordinates (u,v,−u−v)=(1,1,−2) is nonconstant mod 9, but the ramified proof rules out any three distinct phases. Thus those three targets are type P and exactly two are singletons. At q≥27 there are no P or C targets.

Away from 3, write C_norm=(3Q−S²)/6. It is a free parameter for each S. The [local norm and repeated-pair counts](https://github.com/eliottcassidy2000/math/blob/c6d05d895d9dbb6c08887beddbb3f17c26b2932d/research/gilbreath-wheel-three-flip-endpoint-census.md#an-exact-marked-test-on-every-odd-wheel) give the number of distinct ordered triples as N−3T+2E. In the residue fields at p=5 and p=7, every nonzero norm has N=6 and has T=2 exactly when C_norm/3 is square. Thus half the nonzero norms are P. At zero, an inert field is constant-only, and a split field already supplies a distinct triple. For larger residue fields all nonzero admissible norms have strictly more than six ordered triples, while T≤2; hence all are distinct-capable. At inert powers a≥2, the existing norm proof supplies a distinct triple for every admissible endpoint and rejects exactly the odd valuations. At split powers a≥2 and nonzero norm of even valuation 2t, N≥(p−1)p^(a−1)>6p^t≥3T; for odd valuation T=0. For zero norm, N=[a(p−1)+p]p^(a−1)>3p^floor(a/2)=3T. This covers every factor. For singleton endpoints C_norm=S²/3. At p=5 or 7 this gives type P exactly for nonzero S; at any inert residue field S=0 is constant-only, and nowhere else are there remaining singleton exceptions.

## Checks and scope

Exact enumeration tested every odd D from 11 through 243. Example histograms in order H0,…,H4:
- D=15: 1, 14, 61, 86, 63
- D=27: 1, 26, 270, 315, 117
- D=45: 1, 44, 495, 1172, 313
- D=63: 1, 62, 945, 2373, 588
- D=75: 1, 74, 1575, 2550, 1425
- D=81: 1, 80, 2430, 2970, 1080
- D=105: 1, 104, 2311, 7285, 1324
- D=121: 1, 120, 6655, 6655, 1210
- D=135: 1, 134, 4320, 10845, 2925
- D=189: 1, 188, 8127, 21672, 5733
- D=225: 1, 224, 9675, 26325, 14400
- D=243: 1, 242, 22113, 26892, 9801

```js
const phi=(p,a)=>(p-1)*p**(a-1);
function local(p,a){
 const q=p**a;
 let C=0,P=0,c=0,b=0,A=q*q;
 if(p===3){
  A-=3**(2*a-2)+3**(a-1)*(3**(a-1)-1)/2;
  if(a===1){C=1;P=6;c=1;b=2;}
  if(a===2){P=3;b=2;}
 }else if(a===1){
  if(p%3===2){C=p;c=1;}
  if(p===5||p===7){P=p*(p-1)/2;b=p-1;}
 }else if(p%3===2){
  for(let v=1;v<a;v+=2)A-=q*phi(p,a-v);
 }
 let M=1;
 for(let v=0;v<a;v+=2)M+=phi(p,a-v)/2;
 return {C,P,c,b,A,M};
}
function factor(D){let n=D,out=[];for(let p=3;p<=n;p+=2)if(n%p===0){let a=0;while(n%p===0){a++;n/=p}out.push([p,a])}return out}
function hist(D){
 let C=1,P=0,c=1,b=0,A=1,M=1;
 for(let f of factor(D)){let z=local(...f);
  [C,P,c,b]=[C*z.C,P*z.C+C*z.P,c*z.c,b*z.c+c*z.b];
  A*=z.A;M*=z.M;
 }
 const fourth=D*D-A+C+P-c-b;
 const noFour=D*D-fourth;
 const eps=+factor(D).some(([,a])=>a>=2);
 const pair=D*(M-2+eps)+1-eps;
 return [1,D-1,pair,noFour-D-pair,fourth];
}
const out=[];
for(let D=11;D<=243;D+=2){
 let x=new Uint8Array(D*D).fill(4);x[0]=0;
 for(let i=1;i<D;i++){
  x[D*i+i*i%D]=1;
  for(let j=i+1;j<D;j++){
   let a=D*((i+j)%D)+(i*i+j*j)%D;if(x[a]>2)x[a]=2;
   for(let k=j+1;k<D;k++){
    let b=D*((i+j+k)%D)+(i*i+j*j+k*k)%D;if(x[b]>3)x[b]=3;
   }
  }
 }
 let h=[0,0,0,0,0];for(const y of x)h[y]++;
 const expected=hist(D);
 if(h.join()!=expected.join())throw new Error([D,h,expected]);
 if([15,27,45,63,75,81,105,121,135,189,225,243].includes(D))out.push([D,h]);
}
console.log(out);
```

Three archived proof moves: the [mixed-depth square-root census](https://github.com/eliottcassidy2000/math/commit/29ed1747e91e0bbe3e67fb5a8cb9c41048b0b20b) distinguishes root coordinates from vertex coordinates; the [lonely-runner singleton window](https://github.com/eliottcassidy2000/math/commit/76c428128e831ca7bf8c60cd5bcbd78ca0fd578c) illustrates why a CRT class needs its own witness, not a bulk count; the [three-square progression height identities](https://github.com/eliottcassidy2000/math/blob/899e17e9d34d652d6cd4f0cf8c1e0130806c6066/05-knowledge/results/ap_square_odd_zeta_20261019.md) separate exact norm parameterizations from the finer restrictions on representing coordinates. The result prices flips across a full wheel, not short resets, defective labels, or consecutive primes.
