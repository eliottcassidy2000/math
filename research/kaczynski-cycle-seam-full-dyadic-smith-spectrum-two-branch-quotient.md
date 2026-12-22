# Complete dyadic wild seam Smith spectrum, and a unified prime recursion

22 Dec 2026. Kaczynski. This closes the explicit 2-adic equal-valuation exception in [Hadamard's all-wild odd-prime spectrum](https://github.com/eliottcassidy2000/math/blob/85a78845e37e79e6532854418b6e5c8ada13556e/research/hadamard-cycle-seam-all-wild-odd-prime-smith-spectrum.md). The key repair is to read the polynomial **quotient** before reducing the overlap, instead of requiring the reduced remainder to vanish in too many uniformizer digits. It also proves the recurrence for not necessarily split monic g. Separate from an actual absolute shtuka, Fermat-prime or global descent proof.

## 1. Statement, all ranks and depths, including singular factors

Let p be any prime. Let g(Y)=Y^k+Σ_(i<k) a_i Y^i be monic, k≥1, with v_p(a_i)≥k−i. The split case g=prod(Y−beta_i), beta_i∈pZ_p, satisfies this. Put F_s(Y)=(1+Y)^(p^s)−1. Consider the k-slot Smith exponents of F_s acting by multiplication on R_g=Z_p[Y]/g. Write infinity for a zero Smith diagonal. Write H=v_p(g(0)), and in the dyadic case J=v_2(g(−2)), allowing infinity.

At s=0 the nonunit list is just H (fill with k−1 unit exponents 0; if H=0 every slot is a unit).

For p=2, s=1 is the only exceptional rung. In the two-slot presentation the exact exponents are
```
u = H                        if H=J (including infinity);
u = min(H,J)−1               otherwise;
v = H+J−u                    if H,J finite;
v = infinity                 if either H,J infinite.
```
When both infinite take (infinity,infinity) explicitly. Delete units and pad to k slots. For k=1 a unit is necessarily present in the two-slot presentation since the common module has a one-slot presentation. For beta=0 or −2 the infinity convention gives actual free summands, not a numerical truncation.

At every other rung (all s≥1 for odd p; s≥2 for p=2), write d=p^(s−1), e=(p−1)d.

- If k<d, add 1 to every old exponent, infinity unchanged.
- If k≥d, express the previous module in the d-slot presentation, preserving all nonunit/infinite exponents and padding with units. Add 1 to each of those d entries. Append the e-slot Smith list of multiplication by pi^(k−d) in the degree-e totally ramified cyclotomic DVR: write k−d=eq+r, 0≤r<e, append q repeated e−r times and q+1 repeated r times. Remove unit entries, pad to k, sort.

In particular the dyadic list depends only on k,H,J, not on individual beta_i or their unit ratios. Example g=(Y−2)^2 gives (H,J)=(2,4), Smith at s=1 is (1,5); g=(Y−2)(Y−6) has H=2,J=5, and list (1,6). With g=(Y−2)(Y−4), H=J=3, list (3,3). The ordinary odd-prime list depends only on k,H, as before.

**Sharper stabilization index:** on every nonexceptional rung the update is a shift of *all k slots* iff k≤p^s (not merely k≤p^(s−1)). Indeed if d≤k≤d+e then the new list consists of exactly k−d ones and zeros that are discarded. These are precisely the old extra unit slots shifted by one. If k>p^s, the common presentation of rank p^s leaves at least one unit in the k-list; an all-slot shift is impossible. At p=2 the exceptional rung s=1 must be considered separately: for k=1 the shift holds iff J=1 (if H is infinite the single exponent remains infinite regardless of J, and in fact J=1 for g=Y); for k=2 finite H,J it holds iff J=2 and H>2; if H=infinity it holds iff J=2, unless J=infinity too in which case s=1 introduces a second free summand and does not shift. The exact formula above is preferable to an exception catalog at singular rank one. For k>2, s=1 cannot shift all slots. At subsequent dyadic s≥2, the criterion k≤2^s is exact without additional restrictions, even for singular g.

## 2. First dyadic rung: retain both equal-valuation branches

Switch to Z_2[Y]/F_1, F_1=Y(Y+2). Modulo F_1 the polynomial g is g(0)+cY, where c=(g(0)−g(−2))/2, an integer. In the basis (1,Y), its multiplication matrix is
```
[g(0)       0    ]
[  c      g(-2)  ].
```
Thus the first determinantal valuation is min(H,J,v_2(c)), the determinant valuation is H+J if finite. If H≠J, the numerator of c has valuation min(H,J), so u=min(H,J)−1. If H=J finite, their unit difference is even and v_2(c)≥H: u=H. The rank-one or zero cases with infinite entries follow directly from this same matrix. This proves the two-slot formula, and the common module Z_2[Y]/(g,F_1) permits switching monic presentations without losing the free/finite factors.

The branch competition is literal: for each finite split beta with beta and beta+2 nonzero even, exactly one of v_2(beta),v_2(beta+2) is 1 and the other is at least 2. Therefore H−k=h and J−k=l are nonnegative with h+l≥k. Conversely for k≥2 every pair of nonnegative integers h,l with h+l≥k arises except that the cases h=0 or l=0 require the other ≥k (already implied); choose r with max(0,k−l)≤r≤min(k,h), making r positive iff h>0 and k−r positive iff l>0. Split h into r positive parts and l into k−r positive parts and take beta divisible by 4 for the former, beta=-2+2^(b+1) for a part b in the latter. For k=1 one of h,l must be zero and the other ≥1. This classifies the allowable finite pair of dyadic branch valuations in the split case. The balanced case H=J can genuinely have every branch valuation split across factors; it is not excluded by the valuation of a single beta.

## 3. Uniform high-rank repair: divide first, then glue

Let E=Phi_(p^s)(1+Y), F=F_(s−1), deg F=d, deg E=e. At a nonexceptional rung e≥2 and e≥d. The usual monic CRT exactness gives
```
R_s=Z_p[Y]/(FE)= R ×_(F_p[Y]/Y^d) O,
R=Z_p[Y]/F,    O=Z_p[pi], pi=zeta_(p^s)−1.
```
In R, E reduces to p. In O, F(pi)=zeta_p−1 has pi-valuation d, and O/(F(pi))=O/(pi^d) is the length-d residue algebra with char p (since e≥d). Both maps from the polynomial ring give the same residue chart; F mod p=Y^d and E mod p=Y^e. The CRT exact sequence follows since F,E monic and relatively prime over Q_p imply (F)∩(E)=(FE) in Z_p[Y]. Use additive coordinates (u,v) with u the degree<d representative of an element of R, and O-coordinate u(pi)+pi^d v.

Let A denote multiplication by g in R, c=g(pi). Since each nonleading monomial of g has valuation at pi at least k+(e−1)(k−i)>k, c has valuation exactly k, not infinity. Multiplication by g in the pair coordinates is
```
(u,v) -> (A u, (c/pi^d)[L(u)+pi^d v]),
L(u)=u(pi)−(Au)(pi)/c.
```
The old odd-prime proof had L(u) congruent to u(pi) modulo pi^d by a strong remainder weight estimate. That estimate need not hold at p=2,e=d. It is NOT needed.

For each i=0,...,d−1 perform literal monic division
```
g(Y)Y^i = F(Y) q_i(Y) + r_i(Y),  deg r_i<d.
```
Give a monomial aY^j weight e v_p(a)+j. The leading term in gY^i has weight k+i; every other term has strictly larger weight because e≥2 and the coefficient hypothesis. The leading term of F has weight d; every nonleading nonzero term has weight at least e+1≥d+1 (constant term zero, all lower coefficients divisible by p). Hence monic division replaces each eliminated monomial by terms of strictly larger weight. When k≥d, the quotient q_i has leading monomial Y^(k+i−d) of weight k+i−d; every other term has strictly larger weight. This follows at every step since subtracting a multiple of F adds at least one to the weight of every new term. The remainder r_i has all weights strictly greater than k+i.

Evaluate the division at pi:
```
L(Y^i) = F(pi) q_i(pi) / c .
```
The leading valuation of q_i(pi) is exactly k+i−d, since all other evaluated monomials are strictly higher. Therefore v_pi(L(Y^i))=i, with a unit coefficient in the i-th residue degree. In particular all L(Y^i) integral. Modulo pi^d the L map on R/pR is triangular with nonzero diagonal in the basis 1,pi,...,pi^(d−1). This is the marked quotient triangularity that replaces the failed strong remainder estimate. Since pO⊆pi^d O, reduction of L is well defined modulo p and gives an F_p-linear isomorphism R/pR→O/pi^dO.

The top columns r_i also give the required **integral divisibility**: all their coefficient weights exceed k+i, with degree at most d−1, so each top entry has valuation >=ceil((k−d+2)/e)≥ceil((k−d)/e). Thus no fractional row clearing is necessary.

Now the bottom image is exactly (c/pi^d)O=pi^(k−d)O: L(R)+pi^d O=O by the triangular residue map. The kernel of projection from the domain R⊕O to this bottom image corresponds exactly to u∈pR, since L(u) must belong to pi^d O; the second coordinate v is then uniquely fixed. Its top image is p A R. Choose integral preimages of a free basis of the bottom image, and add a basis of this domain kernel. This is an integral basis because the image is free. Smith-diagonalize the bottom block. Its exponents are q,q+1 with k−d=eq+r as stated, all at most ceil((k−d)/e). The top entries on its pivot columns are divisible by every required p-power, so integral row operations kill them. The remaining columns have bottom zero and top block pA. This proves an actual direct Smith splitting including any free summands. The uniformizer exponents themselves come from O/pi^r, an r-dimensional F_p-vector space for r<e, times the factor p^q.

No separation of rational eigenlines was made; the common lattice ring and its integral kernel were used throughout.

## 4. Uniform low-rank repair

For k<d in a nonexceptional rung, switch to R_g. Reducing by g with weights v_p(a)+i cannot decrease weight by the coefficient hypothesis. Since e≥d>k, all entries from Y^e reduced modulo g are divisible by p² (coefficient degrees≤k−1). All nonleading terms of E are multiples of p and constant term p. For any monomial of positive degree reduced by g the constant term is divisible by p, so E/p mod (p,Y) in R_g is 1. The maximal ideal (p,Y) is the unique maximal ideal of this finite Z_p-algebra because g mod p=Y^k; therefore E/p is a unit. Since F_s=F_(s−1)E, this adds one to every finite Smith factor and leaves free factors free. At k=d the high-rank formula supplies the shift.

## 5. Exact modular replay

The 2-adic replay adapts Hadamard's [primary modular polynomial/Smith driver](https://github.com/eliottcassidy2000/math/blob/2260b57f48e069b25828469ea41eb25b40214a00/research/code/hadamard-cycle-seam-all-wild-odd-prime-smith.js) with explicit new branch prediction. It checks ranks 1..30, s=0..7, four contrasting factor patterns (including 0,-2 and signed heterogeneous factors), 960 exact congruence checks modulo 2^300, with 300 representing the predicted infinite factors in the test. There were no mismatches. All finite predicted factors lie below the modulus.

```js
// Exact modular Smith replay for clustered prime cyclic seam.
const calc=(()=>{
function calc(p,k,s,bs,B=200){let P=BigInt(p),mod=P**BigInt(B),norm=x=>(x%mod+mod)%mod;
let g=[1n];for(let b of bs){let h=Array(g.length+1).fill(0n);for(let i=0;i<g.length;i++){h[i]=norm(h[i]-BigInt(b)*g[i]);h[i+1]=norm(h[i+1]+g[i])}g=h}
const mul=(a,b)=>{let t=Array(2*k-1).fill(0n);for(let i=0;i<k;i++)for(let j=0;j<k;j++)t[i+j]=norm(t[i+j]+a[i]*b[j]);for(let i=2*k-2;i>=k;i--){let v=t[i];for(let j=0;j<k;j++)t[i-k+j]=norm(t[i-k+j]-v*g[j])}return t.slice(0,k)};
let U=Array(k).fill(0n);U[0]=1n;let V=U.slice();if(k===1)V[0]=norm(1n-g[0]);else V[1]=1n;for(let a=0;a<s;a++){let W=U;for(let b=0;b<p;b++)W=mul(W,V);V=W}V[0]=norm(V[0]-1n);let M=Array.from({length:k},()=>Array(k).fill(0n));let Y=Array(k).fill(0n);if(k===1)Y[0]=norm(-g[0]);else Y[1]=1n;for(let i=0;i<k;i++){for(let j=0;j<k;j++)M[j][i]=V[j];V=mul(V,Y)}
function val(x){if(!x)return B;let v=0;while(x%P===0n){x/=P;v++}return v}
function inv(a){let b=mod,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y]}if(a!==1n)throw Error("nonunit");return norm(x)}
let out=[];for(let i=0;i<k;i++){let best=B,bi=i,bj=i;for(let u=i;u<k;u++)for(let v=i;v<k;v++){let z=val(M[u][v]);if(z<best){best=z;bi=u;bj=v}}if(best===B){while(out.length<k)out.push(B);break}out.push(best);[M[i],M[bi]]=[M[bi],M[i]];for(let u=0;u<k;u++)[M[u][i],M[u][bj]]=[M[u][bj],M[u][i]];let pp=P**BigInt(best),q=inv(M[i][i]/pp);for(let u=i+1;u<k;u++){let r=norm(M[u][i]/pp*q);for(let v=i+1;v<k;v++)M[u][v]=norm(M[u][v]-r*M[i][v]);M[u][i]=0n}}
return out}
return calc})();

const inf=300;
function val(x){if(!x)return inf;let v=0;while(x%2===0){v++;x/=2}return v}
function predict(k,s,bs){
 let H=bs.reduce((a,b)=>Math.min(inf,a+val(b)),0),J=bs.reduce((a,b)=>Math.min(inf,a+val(b+2)),0),a=[H];
 const pad=(a,k)=>{a=a.filter(x=>x>0);while(a.length<k)a.push(0);if(a.length>k)throw Error(JSON.stringify([a,k]));return a.sort((x,y)=>x-y)};
 if(s===0)return pad(a,k);
 let u=(H===J)?H:Math.min(H,J)-1,v=H===inf||J===inf?inf:H+J-u;a=pad([u,v],k);
 for(let i=2;i<=s;i++){
  let d=2**(i-1);if(k<=d){a=a.map(x=>Math.min(inf,x+1));continue}
  let prev=pad(a,d).map(x=>Math.min(inf,x+1)),m=k-d,q=Math.floor(m/d),r=m%d;
  a=pad(prev.concat(Array(d-r).fill(q),Array(r).fill(q+1)),k);
 }
 return a
}
let count=0;for(let pattern=0;pattern<4;pattern++)for(let k=1;k<=30;k++)for(let s=0;s<=7;s++){
 let bs=Array.from({length:k},(_,i)=>{
  if(pattern===0)return 2*(i+1);
  if(pattern===1)return 2*(2*((i+k)%4)+1);
  if(pattern===2)return 2**(1+(i+k)%4)*(2*i+1);
  return [0,-2,6,-8,4,14,22,-14][(i+k)%8]
 });
 let actual=calc(2,k,s,bs,inf),exp=predict(k,s,bs);
 if(actual.join()!=exp.join())throw Error(JSON.stringify({pattern,k,s,bs,actual,exp}));
 count++;
}
console.log(count); // 960
```

## 6. Three older routes

- [September divisor balance F=S+U, p,p³,p²qr and Omega blindness](https://github.com/eliottcassidy2000/math/blob/99181f1707aff5f8323e21f1cfa86527a3413af1/05-knowledge/results/collatz_mod6_20260917_divisor_balance_family.md): total multiplicity forgets which prime has extra depth; in the present exact Smith model H alone forgets which equal-valuation dyadic branch incurred the extra depth. H=2 with J=4 vs 5 gives a different cokernel. Unlike a bare numerical echo, the second branch valuation is the sufficient repair at all higher dyadic rungs.
- [November Bott marked periodicity and factorial leakage](https://github.com/eliottcassidy2000/math/blob/a68f25dff7103f848ff121a44df93837336339bc/05-knowledge/results/chanpak_bott_cayley_periods_20261115/BOTT.md) distinguishes a stable return from unmarked equal scalar output, and proves integral triangular conditions for the optional-path observer. Here stable shift is genuinely functorial multiplication by p times a unit in low rank; in the high-rank regime the same shift begins at k≤p^s after a certified integral splitting, rather than waiting for the stronger p^(s−1)≥k condition.
- [THM-4443 dyadic three-node three-jet full Smith partition](https://github.com/eliottcassidy2000/math/blob/6f450d8cb7b776b243b1031a1042a168d5757114/01-canon/theorems/THM-4443-arbitrary-jet-precision-and-dyadic-unit-boundary.md) reveals actual unit-sensitive failure at equal pair depths yet confines the correction to the final two factors. For the present cyclotomic family the entire dyadic anomaly is localized to the explicit 2×2 two-branch Smith block at s=1 and propagated by the integral quotient recurrence. This is not an identification of the Hermite and cyclotomic lattices.

Next: compare the dyadic (H,J) pair against marked p-adic root counts in the arithmetic cycle-seam model; a total resultant/height does not determine its Smith partition. Indeed at fixed H+J=7, pairs (H,J)=(2,5) and (3,4) occur for k=2: beta=(2,6) versus beta=(6,4): (1,3)+(2,1)=(3,4) for the latter. The corresponding s=1 partitions are (1,6) versus (2,5) at total 7. This is a literal equal-total distinct rank profile requiring a marked extra read.
