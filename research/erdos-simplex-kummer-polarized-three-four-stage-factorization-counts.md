# Exact marked polarized factorization counts after the canonical first division

Extends [Gauss's all-rank simplex Kummer Smith theorem](https://github.com/eliottcassidy2000/math/commit/d50c6bc2faad2fd30496ff88a305191c0174a329), independently [Hadamard's folded proof](https://github.com/eliottcassidy2000/math/commit/0fdc28eed54b979e65c6468fa97d0f1b3ca71e64), and Parmenides's genus-17 two-stage quotient count. We count geometric marked factorization chains of a fixed polarized isogeny through principal polarizations. This does not identify quotient varieties under automorphisms, and does not assert Galois descent.

Let f:A->B be a polarized isogeny between principally polarized g-folds over an algebraically closed field of characteristic zero, f^*lambda_B=2^m lambda_A. Then K=ker(f) is maximal isotropic in A[2^m] for its Weil pairing. For all counts below, a multiplier-2 division is given by a Lagrangian L in A[2] contained in K. The quotient A/L has its unique compatible principal polarization, and the residual multiplier is reduced by one power of 2. (See the usual [polarized quotient criterion](https://members.loria.fr/JKieffer/files/isogenycourse.pdf#page=10).)

Write Lag(c)=product_{i=1}^c(2^i+1), and [c j]_2 for the Gaussian binomial.

## 1. The symplectic flag in the socle and the correct quotient profile

Set T_i=K[2] intersect 2^(i-1)K for i=1,...,m. In symplectic 2^m-torsion coordinates, an element a in T_i has representative 2^(m-1)x with 2^(m-i)x in K. Likewise b in T_(m+1-i) gives 2^(i-1)y in K. The e_(2^m) pairing of these representatives equals e_2(a,b); hence T_i is orthogonal to T_(m+1-i). The paired elementary-divisor multiplicities of the listed kernels give equal complementary dimensions, so T_i^perp=T_(m+1-i). In particular T_1 is coisotropic with radical T_m. Every Lagrangian L contained in T_1 must contain T_m.

If L is a subspace of K[2], the number of cyclic factors at exponent i which are shortened by one in K/L is exactly
```
dim(L intersect T_i) - dim(L intersect T_(i+1)).
```
This follows from |2^j(K/L)|=|2^jK|/|L intersect 2^jK| by comparing consecutive j. It is not sufficient to know only the order of L.

## 2. Multiplier 8: three remaining stages

Suppose K has profile (Z/2)^c × (Z/4)^c × (Z/8)^d, so g=c+d. T_m=T3 has dimension d. The quotient Q=T1/T3 is symplectic dimension 2c, and W=T2/T3 is Lagrangian in Q. First choose an arbitrary Lagrangian Lbar in Q and put j=dim(Lbar intersect W).

The exact first-stage number at this j is
```
N_c(j)=[c j]_2 * 2^((c-j)(c-j+1)/2).
```
Choose the intersection j-plane in W; on the quotient by it the Lagrangian is transverse to W/S, hence the graph of a symmetric (c-j)×(c-j) matrix. The first quotient's kernel profile is
```
K/L ≅ (Z/2)^(2j) × (Z/4)^(c+d-j).
```
Indeed reductions at exponents 1,2,3 are c-j,j,d. The residual multiplier 4 has a coisotropic 2-socle whose symplectic quotient has dimension 2j; hence the second stage has Lag(j) choices and the last stage is forced. Thus the number of **complete marked chains** of three multiplier-2 quotients is
```
F(c)=sum_{j=0}^c [c j]_2 2^((c-j)(c-j+1)/2) Lag(j).
```
It depends on c, not d. This is the new count, as opposed to the count of only first intermediates Lag(c).

For simplex rank k=6, Gauss gives multiplicities 14,35,35,14. There are 98 cyclic factors, exactly 2g at g=49, hence K[2]=A[2] and the original character map factors through the canonical [2] (polarization multiplier 4). The residual multiplier is 8 and profile has c=35,d=14. After that prescribed first division the exact number is F(35), a 193-digit integer:
```
1177921264282470266395284208485361685893847618134776673106513847794902507200395804896724108809444054701660073241021145887475381472664415269095878365981679300758601530286414692596212090279411217
```
The count of first intermediates alone is Lag(35), and the ratio F(35)/Lag(35) = 110.884452... .

## 3. Full-chain weighting makes the middle dimension asymptotically UNIFORM

Let P=product_{i>=1}(1-2^-i)=0.2887880950866... . Gaussian binomial expansion gives the exact ratio
```
N_c(j) Lag(j)/Lag(c)
 = product_{i=c-j+1}^c (1-2^-i)
   / [product_{i=1}^j (1-2^-i) product_{i=j+1}^c (1+2^-i)].
```
This equals P^-1+O(2^-j+2^(-(c-j))) uniformly. Sum over j:
```
F(c)/Lag(c) = (c+1)/P + O(1).
```
Consequently for a uniformly chosen COMPLETE chain, its j distribution differs in total variation by O(1/c) from the uniform law on {0,...,c}. For a uniformly chosen FIRST intermediate, on the other hand, probability is N_c(j)/Lag(c)= (P^-1+O(...))/Lag(j), which has a Gaussian-in-j tail. Thus a dimension normally bounded at the first stage becomes macroscopic under continuation weighting. This is an exact analogue of why sampling a metagraph node uniformly and sampling a named tiling uniformly produce different laws, not an equivalence of isogenies and tournaments.

## 4. Multiplier 16: four remaining stages

Suppose the residual K has profile (Z/2)^a × (Z/4)^b × (Z/8)^a × (Z/16)^d with b even. Then g=a+b/2+d, radical T4 has dimension d, and Q=T1/T4 is symplectic dimension 2q with q=a+b/2. Its isotropic W=T3/T4 has dimension a and W^perp=T2/T4.

If j=dim(Lbar intersect W), the dimension of Lbar intersect W^perp is q-a+j; this follows by considering the pairing map Lbar -> W^*. Thus the four shortening counts are a-j,b/2,j,d. The new residual multiplier 8 has type (2^(b/2+j),4^(b/2+j),8^(a+d-j)), where the notation means cyclic orders with those multiplicities, and F(b/2+j) complete continuations.

The number of first choices with this j is
```
N(q,a,j)=[a j]_2 * Lag(q-a) * 2^((a-j)(2q-a-j+1)/2).
```
Proof: choose S=Lbar intersect W, quotient by S and replace q,a by q-j,a-j. A Lagrangian disjoint from W projects onto W^* surjectively. Its kernel projects to a Lagrangian in W^perp/W, with Lag(q-a) choices. The lift to W^perp is a graph over this kernel with 2^(a(q-a)) choices. After fixing the kernel, the reduced 2a-dimensional symplectic quotient has a Lagrangian given by W, and the transverse choices are 2^(a(a+1)/2). Multiply to obtain the formula.

Therefore the exact four-stage count is
```
F4(a,b)=sum_{j=0}^a N(a+b/2,a,j) F(b/2+j).
```
For simplex rank k=7, g=129, Gauss gives initial type (20,64,90,64,20). Again the original map factors through [2]; the residual multiplier 16 has a=64,b=90,d=20. The count F4(64,90) has 2,122 decimal digits (first 32: 54282950177105065989607971394101, last 32: 36549830949844825384271240234375); first intermediates Lag(109) have 1,806 digits. This is an exact integer formula with standalone replay, not a numerical extrapolation from the genus-17 case. The prescribed [2] is not counted as two arbitrary multiplier-2 choices; counts start after that canonical division.

Three archive mechanisms:
- [Riemann's mixed Lagrangian strata at arbitrary depth](https://github.com/eliottcassidy2000/math/commit/d8a769514ab26b80ee08e2be97405f644f6e03f0) counts ambient self-annihilating submodules by residue rank. Our recurrence instead fixes the existing kernel and counts complete contained quotient chains.
- [June Clifford cut/cycle audit](https://github.com/eliottcassidy2000/math/commit/ffecbdc7f88ae19111e8cf8f399b0c11022ce207) explicitly distinguishes orthogonal complements from Lagrangians. Here actual Weil orthogonality and the socle radical are necessary before the count.
- [March metagraph quotient spectral weighting](https://github.com/eliottcassidy2000/math/commit/2c2e4917d0f26d05404960fe766560bafb23385f) records class-size versus uniform-class weights in the hypercube projection. Continuation-weighted quotient dimensions here provide a separate exact family with the same sampling distinction.

## Replay
Enumerated actual Lagrangians for c=1,...,4 and checked every intersection count. Exact BigInt evaluation of F and F4; no floating point in integer counts.
```js
function qbin(n,k){let a=1n,b=1n;for(let i=0;i<k;i++){a*=2n**BigInt(n-i)-1n;b*=2n**BigInt(k-i)-1n}if(a%b)throw Error('gauss');return a/b}function Lag(c){let z=1n;for(let i=1;i<=c;i++)z*=2n**BigInt(i)+1n;return z}function Nj(c,j){return qbin(c,j)*(1n<<BigInt((c-j)*(c-j+1)/2))}function F(c){let z=0n,n=0n;for(let j=0;j<=c;j++){n+=Nj(c,j);z+=Nj(c,j)*Lag(j)}if(n!==Lag(c))throw Error('count');return z}
function ip(x,y,c){let mask=(1<<c)-1,z=((x&mask)&(y>>c))^((y&mask)&(x>>c));let b=0;while(z){z&=z-1;b^=1}return b}
for(let c=1;c<=4;c++){let B=new Map([["0",[0]]]);for(let d=0;d<c;d++){let C=new Map;for(let V of B.values())for(let a=1;a<(1<<(2*c));a++){if(V.includes(a)||V.some(x=>ip(x,a,c)))continue;let W=V.concat(V.map(x=>x^a)).sort((x,y)=>x-y);C.set(W.join(','),W)}B=C}let ct=Array(c+1).fill(0);for(let V of B.values()){let j=Math.log2(V.filter(v=>v<(1<<c)).length);ct[j]++}for(let j=0;j<=c;j++)if(BigInt(ct[j])!==Nj(c,j))throw Error([c,j,ct[j],String(Nj(c,j))]);text({c,ct,Lag:String(Lag(c)),chains:String(F(c))})}
let c=35,Lag35=Lag(c),F35=F(c);text({c,Lag:String(Lag35),chains:String(F35),digits:String(F35).length,ratio:Number(F35*1000000n/Lag35)/1000000});
let P=1;for(let i=1;i<=100;i++)P*=1-2**(-i);text({P,C:1/P,ratios:[8,16,35,100].map(c=>[c,Number(F(c)*1000000n/Lag(c))/1000000/c])});
```
```js
function qbin(n,k){let a=1n,b=1n;for(let i=0;i<k;i++){a*=2n**BigInt(n-i)-1n;b*=2n**BigInt(k-i)-1n}if(a%b)throw Error('gauss');return a/b}function Lag(c){let z=1n;for(let i=1;i<=c;i++)z*=2n**BigInt(i)+1n;return z}function Nj(c,j){return qbin(c,j)*(1n<<BigInt((c-j)*(c-j+1)/2))}function F(c){let z=0n,n=0n;for(let j=0;j<=c;j++){n+=Nj(c,j);z+=Nj(c,j)*Lag(j)}if(n!==Lag(c))throw Error('count');return z}
function N(b,a,j){return qbin(a,j)*(1n<<BigInt((a-j)*(2*b-a-j+1)/2))*Lag(b-a)}function F4(a,b){let q=a+b/2,z=0n,count=0n;for(let j=0;j<=a;j++){let n=N(q,a,j);count+=n;z+=n*F(b/2+j)}if(count!==Lag(q))throw Error('N');return z}
for(let a=0;a<=8;a++)for(let b=0;b<=16;b+=2)F4(a,b);let x=F4(64,90);text({digits:String(x).length,first:String(x).slice(0,32),last:String(x).slice(-32),firstStageDigits:String(Lag(109)).length});
```
