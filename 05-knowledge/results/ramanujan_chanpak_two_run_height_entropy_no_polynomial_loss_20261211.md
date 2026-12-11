# Vary both runs: 0.07749 height bits per vertex with a four-prime address

**PROVED in the physical ten-vertex-base +2 family.** Euler's variable
A-run height code admits the full two-run alphabet

    A^(3+12a) B^(3+12b),  a,b>=0.

All superletters induce the same modular transfer for the four-prime
derivative test. Unlike fixing the number of letters, retaining just
its required congruence removes the square-root loss. With a small
fixed fractional reserve for the 2/3/5/7 address, the asymptotic
height-band exponent approaches **0.077493 bits per vertex**, rather
than about 0.046. There is no arbitrary-height or arbitrary-low-residue
selection in this result. At a given order a constant-factor subfamily
can use the same low residues in every band.

## Variable B lengths do not destroy height separation

Compare two different superletter words of the same total physical
length d. Align them only until the first different contact i. If the
difference is in an A-run duration, the longer A-run wins on the
first three positions (the other enters B for at least three).
The longer A-run cannot lose during the entire first 12 positions.
If the difference is in a B-run duration, the shorter run wins on the
first three positions with its next A-run, and again cannot lose during
the first 12 (the other stays B). For the latter case the shorter
B-run must indeed be followed by an A-run: if it ended the word there,
the other word could not have the same length. The guarantee of at
least three next A's comes from the smallest allowed A-run length.
As usual positions beyond the prefix are completed with B when
comparing the leading read.

Set q=3/4. In the leading four-bin read F=P_1+P_2, changing position
j from B to A increases F by at least q^j/4 and at most 3q^j/4,
uniformly in the other contacts. Applying these bounds to the sites
on which the two words disagree gives absolute separation at least

    q^i [1−q^3−3q^12] >= gamma q^d,   gamma=1−q^3−3q^12>0.

The comparison works in the actual contact coordinates even when the
subsequent word boundaries shift. It is not a lexicographic
comparison of the two lengths together.

## The same arithmetic lane after every coded word

For each labelled bin, the transition of a single letter is an
idempotent (possibly zero on a forbidden assignment). Distinct bin
updates commute. The full transition for that letter is the sum of
these idempotents, so splitting by the simultaneous projections
built from E and 1−E makes its nth power a sum with coefficients
j^n, j=0,...,4. For n>=3, these coefficients do not change after
adding 12 modulo 8,3,5,7: the nonunit bases vanish and the unit
orders divide 12. Both A and B can therefore vary independently
in the indicated alphabet. The full superletter transfer is always
the one for A^3 B^3 on those four residue modules.

The finite bin replay verifies that, starting after the first
superletter, its repeated state has periods 8,9,10,7 on those
respective modules. Keep the number k of superletters congruent to
1 mod K=2520. Then append B^48 and append ABB only when n=N−10
is odd. Set r phase n mod 2 and set s from the remaining total
length, reducing mod 12. Since d/6 and k have the same parity,
d≡6 mod12. The 12 small phase tests give first-step valuations
(6,2,1,1) modulo (128,27,25,49). Equality of the forward state
modulo (8,3,5,7) suffices for these tests: each unit power term
in the first-step difference contains a factor respectively
16,9,5,7. This divisibility also holds for each individual
start state (condition on touched bins for the remaining runs).
The [four-prime address argument](kaczynski_chan_pak_joint_2357_prime_address_20261211.md)
now gives independent higher lifts over the selected branch's lows.

For sufficiently large fixed n choose d=6m, m odd, within a bounded
distance below (1−eta)n/2 for any fixed 0<eta<1. Every dial run must be
deep enough for the desired precision, and keep s>=d+40. Shifting the
earliest possible change from the code after d to after d+48 bounds
the error from the extra contacts in the leading read by 3q^(d+48).
The leftover finite-B last-visit error is at most 91050 q^s in
height normalized by 4^n. With the inherited factor 2832 converting
F to normalized height, these errors are smaller than half the
height separation margin even after comparing two boards. Thus all
readouts within distinct code bands remain disjoint, including both
endpoints of the physical +2 edit for large n. The r variation reserves
a linear range in n; the product of requested higher-prime input
moduli may be taken up to the number of available parity/phase slots.
Using the same first permissible r for every word lets one group all
bands by their lows modulo (64,9,5,7); pigeonholing loses only a fixed
factor, not a power of n.

## Exact entropy without a square-root loss

Measure length in blocks of six contacts, z per unit. A superletter
has weight 1+2(a+b), so its generating function is
G(z)=z/(1−z^2)^2. Summing over all allowed k gives exactly

    A(z)=G(z)/(1−G(z)^K).

Its smallest positive pole rho satisfies rho=(1−rho^2)^2.
On |z|=rho equality in the triangle bound for |G(z)| demands
the odd support terms have the same phase, so z=±rho are the
only boundary poles. They are simple; K is even, so A is odd.
Consequently along odd m,

    [z^m]A(z) = (2/(K rho G'(rho))) rho^(-m) + O(R^(-m))

for some R>rho. The main term is exponential with a constant, not
m^(-1/2). Equivalently, the exact coefficient is the sum over
k≡1 mod K, k<=m, of binom((m−k)/2+2k−1,2k−1), counting only
nonnegative integral (m−k)/2. This is the entropy of the stated
alphabet and its control restriction, not a global upper bound.
With d≈(1−eta)n/2, the attainable exponent is
(1−eta) log2(1/rho)/12; rho≈0.524888599.

## Archive and checks

Euler's variable-run continuation provided the 3/15 A choices and the
initial phase guard. Parmenides independently obtained the same full
two-run alphabet and exponential rate by fixing the number of letters.
The periodic generating function here keeps the entire allowed count
class, recovering the constant factor instead of a square-root loss. [March S89c](https://github.com/eliottcassidy2000/math/commit/6285d2044893da2698ee4589a97a1818c4df524a)
distinguished supercritical composition from finite count factors;
here the exact periodic language is used before taking its growth rate.
[Flajolet–Sedgewick, V.2.2 and Theorem V.1](https://algo.inria.fr/flajolet/Publications/book.pdf#page=310)
locate the dominant pole by the supercritical sequence equation;
the explicit two-pole calculation above handles the residual parity.

The exact replay verifies the four periods, 12 derivative phases,
and the beta-free coefficient fixtures across the first change of
allowed k. The upper bound involving q is proved directly above.

```js
function aut(poly,mod){let ns=0,st=[],ends=[],starts=[];for(const [tex,coef] of Object.entries(poly)){if(coef%mod===0)continue;let len=tex.length,rad=[...tex].map(c=>c==="Q"||c==="R"?3:2),n=rad.reduce((p,r)=>p*r,1),w=rad.map((r,i)=>rad.slice(0,i).reduce((p,v)=>p*v,1));
starts.push(ns);
for(let i=0;i<n;i++){let d=rad.map((r,j)=>Math.floor(i/w[j])%r);ends.push(d.every((v,j)=>v===rad[j]-1)?coef%mod:0);let tr=[[new Map(),new Map()]];let ss=[new Map(),new Map()];for(let a=0;a<2;a++)for(let j=0;j<len;j++){if(!d[j]&&a===0&&(tex[j]==="P"||tex[j]==="R"))continue;let dd=(rad[j]===2||a===1)?1:2;let u=i+ns+(dd-d[j])*w[j];ss[a].set(u,(ss[a].get(u)??0)+1);}st.push(ss);}ns+=n;}
return {ns,st,ends,starts,mod};}
function mul(M,v,a){const x=new Array(M.ns).fill(0);for(let j=0;j<M.ns;j++)if(v[j])for(const [i,k] of M.st[j][a])x[i]=(x[i]+v[j]*k)%M.mod;return x;}
function dual(M,v,a){return M.st.map(s=>{let x=0;for(const [i,k] of s[a])x+=v[i]*k;return x%M.mod;});}
function init(M){let x=new Array(M.ns).fill(0);for(let i of M.starts)x[i]=1;return x;}
function rd(u,v,M){let s=0;for(let i=0;i<u.length;i++)s+=u[i]*v[i];return s%M.mod;}
function word(M,s){let v=init(M);for(let c of s)v=mul(M,v,c==="A"?1:0);return rd(v,M.ends,M);}
const p={"R":1060,"RV":2328,"PR":772,"PRV":1396,"RVV":1580,"PRVV":624,"P":4590,"PV":8574,"PP":1224,"PPV":1800,"PVV":4560,"PPVV":576,"":3129,"V":6551,"VV":4190,"Q":2358,"QV":3557,"PQ":4225,"PQV":5580,"PPQ":1396,"PPQV":1248,"QR":308,"QRV":434,"PQR":258,"PQRV":256,"RVVV":312,"PVVV":576,"VVV":768,"QVV":1256,"PQVV":1560,"QRVV":128,"QQ":226,"QQV":176,"PQQ":434,"PQQV":256,"PPQQ":128};
for(const [m,period] of [[8,8],[3,9],[5,10],[7,7]]){
 const M=aut(p,m), B=v=>{for(let j=0;j<3;j++)v=mul(M,v,1);for(let j=0;j<3;j++)v=mul(M,v,0);return v;};
 const v0=B(init(M));let v=v0;
 for(let j=0;j<period;j++)v=B(v);
 if(String(v)!==String(v0))throw Error("period "+m);
}
for(let n=0;n<12;n++){
 const u=n%2,head="AAABBB"+"B".repeat(48)+(u?"ABB":""),v=(n-head.length-u+120)%12;
 for(const [m,power] of [[128,64],[27,9],[25,5],[49,7]]){
   const M=aut(p,m);
   const x=Array.from(head).reduce((z,b)=>mul(M,z,b==="A"?1:0),init(M));
   function H(r,s){let z=x;for(let j=0;j<r;j++)z=mul(M,z,1);for(let j=0;j<s;j++)z=mul(M,z,0);return rd(z,M.ends,M);}
   const delta=(H(48+u,36+v)-H(36+u,48+v)+m)%m;
   if(!delta || delta%power)throw Error("phase");
 }
}
function bin(n,k){let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-k+j)/BigInt(j);return x;}
function A(m){let x=0n;if(m%2)for(let k=1;k<=m;k+=2520)x+=bin((m-k)/2+2*k-1,(m-k)/2);return x;}
if(A(2520)!==0n||A(2521)!==1262n||A(2523)!==6304n)throw Error("coefficient");
console.log("periods, phases and coefficients verified");
```
