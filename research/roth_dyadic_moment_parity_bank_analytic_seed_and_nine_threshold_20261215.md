# A constructive parity bank for dyadic moments, with a sharp nine-slip threshold

[The eight-slip decoder](https://github.com/eliottcassidy2000/math/blob/0ef7ddb18c0997c2a017d7a0f8c172e1f9b3801f/research/roth-eight-dyadic-slips-exact-parity-moment-decoder.md) uses a finite mod-32 certificate to get a nonsingular lift with prescribed moments. [The independent three-bit characterization](https://github.com/eliottcassidy2000/math/blob/4abbf477aeffec63943adaf1dd99f32b95635f45/research/roth-eight-slip-mixed-moment-three-bit-decoder.md) removes the lookup for deciding weak feasibility, but still uses that certificate to construct a seed. Here is a direct construction that needs no table, prescribes the **exact number of odd entries**, works for every tape length N≥8, and proves the sharp threshold N=9 for realizing every parity-compatible three-moment packet. This is a local moment theorem, not an enlarged terminal Roth witness.

## Statement

Let S,W,U be 2-adic targets for the first three power sums. For N≥8 and 0<n<N, there exist N entries with exactly n odd and these three moments if and only if
```
S ≡ W ≡ U mod 2,       n ≡ W + 2(U−S) mod 8.
```
Necessity is termwise: z²+2(z³−z) is 0 mod 8 for z even and 1 mod 8 for z odd.

## Construct the four counts

Take a provisional list made of 0,1,2,3. Let c count the 2's and d count the 3's; the other two counts are N−n−c and n−d. Put K=2U−3W. The three seed congruences are equivalent to
```
n + 2(c+d) ≡ S (mod 4)
n + 4c ≡ W (mod 8)
−n + 4c + 12d ≡ K (mod 16).
```
Choose c's parity from (W−n)/4 and impose c+3d≡(K+n)/4 mod 4. Both divisions are integral at the indicated precisions: parity gives n≡W mod 4 and K+n≡0 mod 4. These two conditions imply the first congruence, since K≡2S−3n mod 8.

If n≥5, choose c in {0,1} with that parity, then select the required d mod 4 inside 1,…,n−1. Both odd classes occur. If N−n≥5 instead, choose d in {0,1} whose parity makes c have the required parity, then choose c mod 4 inside 1,…,N−n−1. Both even classes occur. The only remaining case is n=N−n=4. If either c or d is required odd, choose that variable as 1 and solve for the other mod 4, using 0,…,3. If both must be even, set c=2 and solve for d mod 4. In every case at least three distinct residue classes mod 4 occur. This uses only the actual counts, no search through a larger tape.

## Lift the seed with an invertible mod-2 map

Select three entries r_i in different classes mod 4 and put z_i=r_i+4t_i, leaving the rest untouched. For moment changes use normalized coordinates
```
ΔS/4 = Σ t_i
ΔW/8 = Σ (r_i t_i + 2t_i²)
(2ΔU−3ΔW)/16 = Σ [3 binom(r_i,2)t_i + (6r_i−3)t_i² + 8t_i³].
```
The seed congruences make the normalized target integral. Mod 2 this polynomial map is linear with columns (1,r_i,binom(r_i,2)+1), since t_i²=t_i in F₂. Its Jacobian over F₂ instead has columns (1,r_i,binom(r_i,2)), since the derivative of the quadratic term vanishes mod 2. Both are invertible: the last two entries are, after one row addition in the first matrix, the two binary digits of r_i, and three different points of the binary square are affinely independent. First solve the map mod 2, then lift one bit at a time by the invertible Jacobian. The three normalized equalities imply the three original moment equalities. This is a constructive proof over Z₂; truncation gives actual integers for any finite rectangular request.

## One additional fourth-moment bit: sharp seventeen-slot threshold

Add a fourth request Q only **modulo 16**, not an exact fourth moment. For every prescribed mixed count n in the theorem, this read is automatic exactly when Q≡n mod 16, because z⁴≡0 or 1 mod 16 according to its parity. Hence the necessary and sufficient conditions for realizing a mixed packet of this kind at length N≥8 are common parity of S,W,U and the existence of 0<n<N with n≡Q mod 16 and Q≡W+2(U−S) mod 8.

In particular N=17 realizes every compatible fourth residue along with the first three exact 2-adic moments: choose n from 1,…,16. It is minimal even if one allows uniform parity. The compatible request (S,W,U,Q)=(0,4,2,0) can be padded to N=16 if realized at a shorter length. Then Q mod 16 forces n=0 or n=16. The all-even case makes U divisible by 8; the all-odd case makes W≡0 mod 8. Both contradict this request. Thus the extra fourth **bit** raises the sharp universal slot count from nine to seventeen, without claiming surjectivity for the full fourth power sum.

## Consequences and limits

For N=8 the nonzero residue in the criterion is exactly the unique allowable odd count, so eight mixed entries exist precisely when the target parities match and W+2(U−S)≠0 mod 8. Rectangular requests can choose any completion of the bits entering those tests; if none qualifies, the original uniform-parity recursion applies. In particular the previously certified count 7,168 mod 32 is explained: for even (S,U), exactly one of four even residues W mod 8 is forbidden, and for odd (S,U) none is forbidden. Thus (3/4)·4096+4096=7168. The congruence construction additionally removes all use of a finite certificate for the Newton seed.

For N≥9, choose n among 1,…,8 with the required residue; every parity-compatible target is attained with mixed parity. This threshold is sharp even allowing uniform parity: the [eight-entry obstruction](https://github.com/eliottcassidy2000/math/blob/0ef7ddb18c0997c2a017d7a0f8c172e1f9b3801f/research/roth-eight-dyadic-slips-exact-parity-moment-decoder.md) shows that (−4,−4,14) is impossible from eight entries. Any representation with fewer entries would pad with zeros to eight. Hence nine is the minimum slot count for unrestricted compatible three-moment realization. The result does not supply any added slot in the released recursion or price the full fourth coefficient or its cross-prime height. In parallel, [Ramanujan independently proved the nine-slot threshold](https://github.com/eliottcassidy2000/math/blob/55ba85fccd430ac764d26f21f095f0fbc520c313/research/ramanujan_roth_eight_slip_mixed_moments_table_free_lift_20261215.md#sharp-uniform-result-nine-variables-remove-every-obstruction-except-common-parity), and [Shannon independently obtained the table-free eight-slot marked chart](https://github.com/eliottcassidy2000/math/blob/3e71256ac4e01b354919a6247a84675b4b271654/research/roth-eight-dyadic-slips-table-free-marked-moment-charts-20261215.md).

Archive comparisons: the [weighted marked staircase](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md) preserves the translation between named capacity and degree, while the [fixed-head Witt clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/witt-compensated-p-curvature-fixed-head.md) is a different local control. Neither argument makes independent the three requests on the same tape.

Optional replay checks 5,408 named-count seeds and independently verifies the mod-32 mixed-image counts 7,168 and 8,192. The proof does not depend on this enumeration.
```js
console.log((()=>{
const mod=(a,m)=>((a%m)+m)%m;
const seed=(N,n,S,W,U)=>{
const mod4=(a)=>mod(a,4);const K=2*U-3*W,q=mod4((K+n)/4),v=mod((W-n)/4,2);
let c,d;
if(n>=5){c=v;d=1+mod4(3*(q-c)-1);}
else if(N-n>=5){d=mod(q-v,2);c=1+mod4(q-3*d-1);}
else {
const p=mod(q-v,2);
if(v){d=p;c=mod4(q-3*d);}
else if(p){c=0;d=mod4(3*q);}
else {c=2;d=mod4(3*(q-2));}
}
const A=[N-n-c,n-d,c,d];
if(A.some(x=>x<0)||A.filter(Boolean).length<3)throw Error("occupancy");
const T=[1,2,3].map(j=>A.reduce((v,k,l)=>v+k*l**j,0));
if(mod(T[0]-S,4)||mod(T[1]-W,8)||mod(2*(T[2]-U)-3*(T[1]-W),16))throw Error("jet");
return A;
};
let nchecks=0;
for(let N=8;N<=20;N++)for(let S=0;S<8;S++)for(let W=S%2;W<16;W+=2)for(let U=S%2;U<8;U+=2)for(let n=1;n<N;n++)if(mod(n-W-2*(U-S),8)===0){seed(N,n,S,W,U);nchecks++}
let Q=new Set([0]);const checked=[];
for(let N=1;N<=9;N++){
const X=new Set();for(const k of Q)for(let r=0;r<32;r++){const m=k>>15,a=k&31,b=(k>>5)&31,c=(k>>10)&31;X.add(((m|(1<<(r%4)))<<15)|(((c+r*r*r)&31)<<10)|(((b+r*r)&31)<<5)|((a+r)&31));}Q=X;
if(N>=8){const Y=new Set([...Q].filter(k=>((k>>15)&5)&&((k>>15)&10)).map(k=>k&32767));let n0=0;for(let S=0;S<32;S++)for(let W=0;W<32;W++)for(let U=0;U<32;U++){const ok=S%2===W%2&&S%2===U%2&&(N>=9||mod(W+2*(U-S),8)!==0);if(Y.has(S|(W<<5)|(U<<10))!==ok)throw Error("table");n0+=+ok;}checked.push([N,n0]);}}
return {nchecks,checked};
})());
```
