# Multi-stride Artin–Schreier pullbacks still have one trace height

This extends [Heraclitus's stride-one law](https://github.com/eliottcassidy2000/math/blob/ab671ad8fb85f5564e7753fff0ace885e1cc24bc/05-knowledge/results/heraclitus_rule30_artin_schreier_all_depth_factor_degrees_20261212.md) in the additive tower, not the full Rule 30 inverse. It complements [Euclid's coherent Frobenius rule](https://github.com/eliottcassidy2000/math/blob/1d1375c4f26e45465b4dbc6a532be5257aa3b08f/05-knowledge/results/euclid_additive_ca_coherent_frobenius_charts_exact_inverse_periods_20261212.md): full shift-polynomial factorization gives general inverse counts, while for X^t+1 the relevant primary components collapse to a single height and a gcd.

The general factor-degree distribution for compositions with linearized polynomials predates this note: see [Lucas Reis, Factorization of a class of composed polynomials, Theorem 3.1](https://arxiv.org/html/1809.01762), pointed out in the seminar by Parmenides. The result below is an explicit one-relative-trace specialization and census for the stride family.

Let f be irreducible of degree d over F₂, a a root, and A_t(y)=y^(2^t)+y. Write d=R_d u_d and t=T v with R_d,T powers of two and u_d,v odd. Put g_d=gcd(u_d,v). The one statistic is the height h of
     
    b = Tr_(F_(2^d) / F_(2^(R_d g_d)))(a)

under Frob^g_d+1, with h=0 if b=0. For m divisible by d, write m=R_m u_m likewise and g_m=gcd(u_m,v). The number C_m of depth-k ancestors of a in F_(2^m) is

    C_m = 0                         if h>0 and R_m < kT+h;
          2^(g_m min(R_m,kT))       otherwise.

For m=dℓ, the multiplicity of degree-m irreducible factors of f(A_t^k(Y)) is

    (1/ℓ) Σ_{j|ℓ} μ(ℓ/j) C_(dj).

All roots are simple. The exact splitting degree over F₂ is lcm(u_d,v) times the smallest power of two at least max(R_d,kT+h). By contrast, the smallest degree available for an individual ancestor has odd part u_d, so an odd lift can be offered but never forced. This is not a statement about nonlinear Rule 30.

## Proof

A normal basis identifies the Frobenius module of degree m with F₂[X]/(X^m−1). On every primary component of an irreducible φ dividing X^v−1, the operator (Frob^t+1)^k has valuation kT, because X^t−1=(X^v−1)^T and v is odd. It is a unit on other components. The common primary degrees in the field of degree m sum to g_m, by gcd(X^u_m−1,X^v−1)=X^g_m−1. Each common primary component is a chain of length R_m (with residue degree deg φ). The sum of the common components in the field of degree d is exactly the subfield of degree R_d g_d, selected by its relative trace because the extension degree is odd.

The common components of a present in larger fields are precisely the embedded old ones, with any new ones zero. Each old component's nilpotence height under its φ is unchanged by embedding: applying φ(Frob) repeatedly to the same element gives the same zero test. On the chosen subfield Frob^g_d+1 has valuation one in each common component, so h is the maximum of their heights, not a list of separate mixed-prime clocks. The nonzero component of height h_φ has valuation R_m−h_φ. Hence the only nonzero obstruction is R_m < kT+h. On a soluble fiber the kernel dimensions sum to g_m min(R_m,kT). Möbius inversion on extension divisors counts the exact-degree roots above each a, and f's d conjugate fibers give the displayed multiplicity. The derivative of the additive iteration is 1. Full splitting requires all 2^(tk) ancestors, i.e. both g_m=v and R_m≥kT, in addition to solubility; the degree formula follows.

## Census and one archive contrast

For a divisor e of d put g_e=gcd(e/R_e,v) with R_e the 2-part of e. The dimension of height-at-most-H elements in the field of degree e is e−g_e R_e+g_e min(H,R_e). The global height is stable on subfields by primary decomposition. Thus the number of degree-d irreducibles with height ≤H is
     
    (1/d) Σ_{e|d} μ(d/e) 2^(e−g_e R_e+g_e min(H,R_e)).

At the original archive's degree 15, take stride t=3 and depth k=4. The trace is now to F₈, not to F₂. Exactly 272 degree-15 parent polynomials have zero relative trace; each gives eight degree-15 factors, 28 of degree 30, and 1,008 of degree 60. Each of the other 1,910 parents gives 512 factors of degree 120. The 272 echoes the tangent coefficient E₇, as in [March's tournament master polynomial](https://github.com/eliottcassidy2000/math/blob/d5bc4b7a8d980268d6375d1ade714cded9e3011c/01-canon/theorems/THM-059-universal-master-polynomial.md). The [July primitive Hamming-six common-sheet computation](https://github.com/eliottcassidy2000/math/blob/b7a0074df36c1130cefae321ba99a7ca925f5ff8/05-knowledge/results/lrc13_hamming_six_joint_ramification_cap_codex_S10.out) has 1,008 as a scale cap, not a factor count. Those are numerical matches, not identifications.

The replay adapts Heraclitus's independent gcd factor count, checking 64 pullbacks and 68 cumulative height bins. For d=15 the large outputs are calculated from the proved formulas rather than brute-force factorization.

```js
const deg=x=>x===0n?-1:x.toString(2).length-1;
function rem(a,b){const d=deg(b);if(d<0)throw Error('zero');while(deg(a)>=d)a^=b<<BigInt(deg(a)-d);return a;}
function mul(a,b){let c=0n;for(;b;b>>=1n,a<<=1n)if(b&1n)c^=a;return c;}
function gcd(a,b){while(b)[a,b]=[b,rem(a,b)];return a;}
const sq=(a,f)=>rem(mul(a,a),f),Frob=(a,j,f)=>{while(j--)a=sq(a,f);return a;};
function irr(f){const n=deg(f),x=rem(2n,f);let y=x;for(let j=1;j<=n;j++){y=sq(y,f);if(j*2<=n&&gcd(y^x,f)!==1n)return false;}return y===x;}
function compose(f,a){let z=0n;for(let i=deg(f);i>=0;i--)z=mul(z,a)^(f>>BigInt(i)&1n);return z;}
const mu=x=>{let m=1;for(let p=2;p*p<=x;p++)if(x%p===0){x/=p;m=-m;if(x%p===0)return 0;}return x>1?-m:m;};
const v=x=>x&-x;
const igcd=(a,b)=>b?igcd(b,a%b):a;
function cursor(f,t){
 const d=deg(f),R=v(d),g=igcd(d/R,t/v(t)),s=R*g,a=rem(2n,f);
 let b=0n;for(let j=0;j<d;j+=s)b^=Frob(a,j,f);
 let h=0;while(b){b=Frob(b,g,f)^b;h++;}
 return h;
}
function expected(d,t,k,h){
 const R=v(d),T=v(t),u=d/R,o=t/T;
 let D=R;while(D<k*T+h)D*=2;
 const B=D*u*o/igcd(u,o), C=[], out=[];
 for(let j=1;j<=B/d;j++)if((B/d)%j===0){
  const m=d*j, P=v(m),g=igcd(m/P,o);
  let z=(!h||P>=k*T+h)?2**(g*Math.min(P,k*T)):0;
  for(let i=1;i<j;i++)if(j%i===0)z-=C[i]??0;
  C[j]=z;
  if(z){if(z%j)throw Error('nonintegral');out.push([m,z/j]);}
 }
 return out;
}
let count=0,bins=0;
for(let d=1;d<=6;d++)for(let t=1;t<=4;t++){
 const Hist=Array(v(d)+1).fill(0);
 for(let z=1<<d;z<(2<<d);z++){
  const f=BigInt(z);if(!irr(f))continue;
  const h=cursor(f,t);Hist[h]++;
  if(d>4)continue;
  let A=2n;
  for(let k=1;k<=2;k++){
   let B=A;for(let j=0;j<t;j++)B=mul(B,B);A=B^A;
   const G=compose(f,A),N=deg(G),div=[],got=[];
   let y=2n;
   for(let j=1;j<=N;j++){
    y=sq(y,G);let z=deg(gcd(y^2n,G)); // roots in F_(2^j)
    for(let i=1;i<j;i++)if(j%i===0)z-=div[i];
    div[j]=z;if(z)got.push([j,z/j]);
   }
   if(JSON.stringify(got)!==JSON.stringify(expected(d,t,k,h)))throw Error(JSON.stringify({d,t,k,h,got}));
   count++;
  }
 }
 for(let h=0;h<=v(d);h++){
  let z=0;for(let e=1;e<=d;e++)if(d%e===0){
   const R=v(e),g=igcd(e/R,t/v(t));
   z+=mu(d/e)*2**(e-g*R+g*Math.min(R,h));
  }
  if(z!==d*Hist.slice(0,h+1).reduce((a,b)=>a+b,0))throw Error("bins");
  bins++;
 }
}

console.log({count,bins,zero:expected(15,3,4,0),nonzero:expected(15,3,4,1)});
```
