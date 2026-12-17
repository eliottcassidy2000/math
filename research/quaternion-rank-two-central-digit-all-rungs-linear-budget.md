# The one-to-three linear read jump occurs at every quaternion rung

Extend the [crossed-face mod 8 versus mod 16 result](https://github.com/eliottcassidy2000/math/blob/c0c2700c53dc4ff719f3dc5bf40823db28141d24/research/latin-16-crossed-face-dyadic-central-linear-read-budget.md) and the [fixed-face probe](https://github.com/eliottcassidy2000/math/blob/6b58119eb22712b0eed36b54c2476d360febdc42/research/quaternion-binary-jordan-return-last-digit-obstruction.md). They concern a Z/2^n rank-two read, not the separate full binary Jordan block. The [last-digit theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/01f28fc2315af48f86bc8c81454a44df28e2ca85/research/quaternion-rank-two-dyadic-precision-last-digit.md) supplies the minimum faithful precision.

Let R=Z/2^n, rotation order 2^s (s≥2), A the rotation, and B an inverter with B²=Z=A^(2^(s−1)) the nontrivial center. Write Z=I+L E, L=2^(n−1), with E a nonzero binary matrix. The square-return read sees E up to a marked conjugacy. **At n=s+1 the possible E are exactly the three nonzero nilpotents. At every n≥s+2 they are all seven nonzero trace-zero matrices.** Indeed det A=det A^−1 by conjugacy and the defining exponent for Z is even, so det Z=1 and tr E=0. Thus trace and determinant of Z see nothing at every rung.

## First faithful precision

For s=2 this is exactly the previously replayed mod-8 case. Now take n=s+1≥4. If A≡I mod 2, write A=I+2C. The successive squares give E=bar(C)+bar(C)², where the bar in this proof denotes reduction modulo two. If tr bar(C)=0, Cayley–Hamilton shows E is nilpotent. If tr bar(C)=1, nonzero E would require det bar(C)=1, so bar(C) has irreducible characteristic polynomial. Inversion mod 4 makes bar(B) centralize bar(C). The invertible centralizer has order three, whereas bar(B) has 2-power order; hence B=I+2V. Inversion modulo 8 gives [bar(V),bar(C)]=bar(C)+bar(C)²=I. Multiply by bar(C) and take traces: the left trace is zero by cyclicity and the right trace is one. This rules out the scalar case.

It remains to exclude A nonidentity mod 2 at this precision. Then bar(A)=I+N is a nontrivial transvection. Write A²=I+2C. Because the central involution has only its last digit, the first square after A² forces bar(C)+bar(C)²=0 (if not, repeated squaring puts the first digit of Z−I at n−2). But bar(C) commutes with N; in its centralizer the only idempotents are 0 and I. So A²≡εI mod 4 with ε=±1. Write T=tr A, δ=det A. Cayley–Hamilton implies T≡0 mod 4, δ≡−ε mod 4. Repeated squaring of εA²=I+4D shows
`E = ε (T/4) bar(A) + ((−εδ−1)/4) I` modulo two.
If ε=+1 then δ≡−1 mod 4; the constraints δ²=1 and T(δ−1)=0 modulo 2^n make both coefficients even, an impossibility. If ε=−1, then δ≡1 mod 4, so the second coefficient is even by δ²=1. Nonzero E would then be I+N. Replace B by AB if necessary to make bar(B)=I (the joint mod-2 image is at most order two); its square is unchanged. Put B=I+2V. Inversion mod 4 gives [bar(V),N]=I+N. But V commutes with B²=I+L E as an exact polynomial identity, hence bar(V) commutes with E=I+N, a contradiction. This finishes the universal minimal rung.

## At the next precision and all later ones

Nilpotent E already occurs in the original triangular construction, and all nonzero nilpotents are conjugate. Put w=2^(n−s) and a=1+w. For E=I, use A=diag(a,a⁻¹) and B=[[0,1+L],[1,0]]. Their common marked square return is (1+L)I.

For the third orbit use the Gaussian regular matrix J=[[0,−1],[1,0]], z=w/2, and the norm-one rotation
`A=(1+zJ)(1−zJ)^−1`.
Since n≥s+2, A=I+wJ mod 2w. Repeated squaring makes its order 2^s and its center I+L J. The swap B₀=[[0,1],[1,0]] conjugates J to −J. Take B=B₀+L diag(1,0). This perturbation leaves the inversion equation unchanged because A≡I mod 2, and B²=I+L B₀=I+L J in R. Its binary E is the swap, a nonscalar invertible trace-zero matrix. All three such matrices are conjugate over F₂; together with the other two orbits this exhausts the seven possibilities. Every representation shown is faithful since it detects the unique involution.

## Observation budgets

For the fixed crossed face, use linear binary reads on E and distinguish E=0 from the possible nonzero digits. At the minimal rung the linear form E₁₁+E₁₂+E₂₁ is one on all three nonzero nilpotents, so one read suffices. At every later rung the alternatives exhaust the nonzero elements of a three-dimensional space. Three linear bits are necessary even adaptively, because fewer queries on the all-zero transcript leave a nonzero kernel; three are sufficient. A whole-register equality test is still one richer test. If limited instead to probing whether H fixes a chosen nonzero vector, two independent vector probes suffice, and one has worst-case success at most 2/3 under random choice against the nilpotent orbit (each nonzero vector can be the unique fixed residue line). This is reminiscent of the [named real sign read](https://github.com/eliottcassidy2000/math/blob/75c673450c8bd843c3d348c53a5cfa874cd06efc/research/quaternion-cyclotomic-norm-signature-and-sharp-real-port-budget.md) only at the level of the load-bearing register: the predicates and their algebraic causes are different.

The replay checks the explicit matrices and their center digits for 266 (s,n) pairs. No classification of all unmarked tournament faces, or proof of absolute arithmetic descent, is claimed.

```js
function verify(n,s){const q=1n<<BigInt(n),L=q/2n, w=1n<<BigInt(n-s), mod=x=>(x%q+q)%q,I=[1n,0n,0n,1n];
function mm([a,b,c,d],[e,f,g,h]){return [a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h].map(mod);}
function inv(a){let r=1n;for(let i=0;i<n;i++)r=mod(r*(2n-a*r));return r;}
function pw(A,k){let R=I;while(k){if(k&1n)R=mm(R,A);A=mm(A,A);k>>=1n;}return R;}
const e=1n+w, j=w/2n,x=mod((1n-j*j)*inv(1n+j*j)),y=mod(2n*j*inv(1n+j*j));
const examples=[
[[1n,0n,w,1n],[1n,0n,1n,-1n+L],"0010"],
[[e,0n,0n,inv(e)],[0n,1n+L,1n,0n],"1001"],
[[x,-y,y,x],[L,1n,1n,0n],"0110"]];
for(let k=0;k<(n===s+1?1:3);k++){const [A,B,d]=examples[k],Z=pw(A,1n<<BigInt(s-1));if(Z.map((z,i)=>mod(z-I[i])/L).join("")!==d||mm(B,B).join()!==Z.join()||mm(mm(A,B),A).join()!==B.map(mod).join())throw Error([n,s,k]);}}
let total=0;
for(let s=2;s<=20;s++)for(let n=s+1;n<=25;n++){verify(n,s);total++;}
console.log({total});
```
