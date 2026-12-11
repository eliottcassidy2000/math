# The alternating tournament ladder has odd-prime clocks and a 13-adic fold

**Proved for the odd-length +2 ladder.** Every prime p≥11 has a branch on
which the parameter gives a bijection at all p-adic depths. But arbitrary
dyadic and ternary pins need not leave that branch available. Already
H≡23 mod 24 forces a 13-adic quadratic fold: modulo 169 the attainable
values are exactly 0, 65, 78, 104, 117, 130 and 156. The same branch has an
exact square-image description at every higher 13-adic depth.

## Local expansion

Take Euclid's [explicit odd-length count and joint two/three clock](https://github.com/eliottcassidy2000/math/commit/e3d8b17c904bac9772a68608eb408e10d6b326b8).
Write it as

    H(k) = A − 10k + (C+Dk)4^k + (E+Fk)9^k + G16^k,
    A=−445/6, C=331066/375, D=4284/25,
    E=66378969/12250, F=59928/175, G=240768/49.

Let p≥11, M=p−1 and fix r mod M. Set H_r(x)=H(r+Mx) using the p-adic
interpolation of each unit power (b^M)^x for b=4,9,16. For
q_b=(b^M−1)/p mod p, one has (b^M)^x≡1+p q_b x mod p².
All the coefficients of H are p-integral. Define

    s_r = −10 + D4^r + F9^r,
    B_r = (C+Dr)4^r q_4 + (E+Fr)9^r q_9 + G16^r q_16,
    c_r = M(D4^r q_4 + F9^r q_9) mod p.

The polynomial mod p is H(r)+Ms_r x. If s_r is a unit, the full expansion
is H(r)+Ms_r x plus a restricted power series divisible by p with
integral coefficients. Such a series is 1-Lipschitz before multiplication
by p. The linear term therefore wins in every difference, so H_r is an
isometry and bijective modulo every p^a (and on Z_p).
At r=0 the slope is 88166/175=2·13·3391/175; at either exceptional prime
the slope at r=1 is nonzero (11 mod 13, 1936 mod 3391).
Thus each p≥11 has a regular branch.

If s_r≡0 mod p, then Q=(H_r−H(r))/p has integral coefficients and

    Q(x) ≡ (Ms_r/p + B_r)x + c_r x² (mod p).

These claims concern full restricted power series, not just polynomial
functions mod p: using exp(x log(b^M)), the coefficients of degrees at
least two are divisible by p² in the exponential, and multiplying by a
linear polynomial reduces this to degree at least three. After division
by p all degrees at least three vanish mod p. If c_r=0 but the displayed
linear coefficient is nonzero, Q is an isometry by the same argument; if
both vanish the image is constant mod p² and requires more analysis.

## Nondegenerate critical branch

Suppose s_r≡0 and c_r≠0. There is a unique x_*∈Z_p with Q'(x_*)=0:
mod p the derivative has a unique simple root, and at each step its
nonzero slope 2c_r determines the unique next digit. Expand around x_*.
With any chosen unit representative c of c_r one has

    Q(x_*+u) = Q(x_*) + c u² (1+p L(u))

for an integral restricted power series L. The binomial square root of
1+p L(u) is a restricted power series congruent to 1 mod p (p odd).
The map u↦u sqrt(1+p L(u)) is an isometry, since it is u plus p times a
1-Lipschitz function. Hence it permutes Z_p and every finite residue
space. In particular the complete image is

    H_r(Z_p) = H_r(x_*) + p c · { y² : y∈Z_p }.

The same substitution gives the exact residue multiset: mod p^a the
branch parameter x is taken modulo p^(a−1), and has the multiplicities of
the square map on that ring. The number of residues, for a≥2, is
1+sum_(0≤j≤(a−2)/2) phi(p^(a−1−2j))/2, separating square valuations
2j and zero. Every residue identified by these formulae is attained by
arbitrarily late k, since its parameter class can be lifted to arbitrarily
large positive integers.

## CRT across the parameter, not just the outputs

For a finite set of primes p≥11, first choose a common residue r mod the
least common multiple L of their periods p−1 and the prescribed
two/three parameter periods. If the chosen branch is regular at p,
then along k=r+Lx the p^a output fills exactly its coset mod
p^min(a,v_p(L)), with a bijective parameter dial after the common power
has been factored out. Indeed the valuation of the output difference is
v_p(L)+v_p(x−y), by the branch isometry, and the finite coset has exactly
as many residues as the resulting dial. These independent parameter
choices join by CRT. A branch need not be regular merely because each
prime has some regular branch.

For instance Euclid's two/three clock gives H(k)≡23 mod 24 exactly when
k≡0 mod 12 in the stable range (evaluate H(12)). This pins r=0 at p=13.
Here H(0)≡156 mod 169 and

    (H(12x)−H(0))/13 ≡ 3x+4x² (mod 13).

Its center mod 13 is x_*=11; the output center is 117 mod 169. This
gives the seven stated residues. If instead one pins the two/three
address corresponding to k≡1 mod 12, the 13-adic dial is regular.
Unpinned, every 13-adic residue was already available. Thus the hidden
compatibility is a genuinely mixed-prime obstruction from a parameter
period, not a separate failure of either input read. The physical
count gap of two is unchanged throughout.

## Exact replay

Scan the 834,934 branches at primes 11 through 3600; all 464 critical
ones in this range have c_r nonzero. This finite statistic is not needed
for the analytic classification. The replay then checks 35,210 actual
counts on regular and critical branches, including the *full
multiplicities* at the indicated folded depths.

```js
const A=-445n,B=-10n,C=331066n,D=4284n,E=66378969n,F=59928n,G=240768n;
const pow=(x,k,p)=>{let r=1n;for(;k;k>>=1n,x=x*x%p)if(k&1n)r=r*x%p;return r};
const m=(x,p)=>(x%p+p)%p, v=(x,y,p)=>m(x*pow(y,p-2n,p),p);
const prime=n=>n>1&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d);
function scan(p){
 const M=p-1n,p2=p*p,qa=(pow(4n,M,p2)-1n)/p,qb=(pow(9n,M,p2)-1n)/p;
 let out=[],a=1n,b=1n;
 for(let r=0n;r<M;r++){
  const dd=v(D,25n,p)*a,ff=v(F,175n,p)*b,s=m(B+dd+ff,p);
  if(!s){
   const t=m(dd*qa+ff*qb,p),exact=Hscaled(r+M,p2)-Hscaled(r,p2), Q=m(exact,p2)/p;
   out.push([Number(r),Number(t),Number(m(Q-M*t,p))]);
  }
  a=a*4n%p;b=b*9n%p;
 }
 return {p:Number(p),crit:out};
}
const den=36750n, exp=[[1n,-445n,6n,false],[1n,-10n,1n,true],[4n,331066n,375n,false],[4n,4284n,25n,true],[9n,66378969n,12250n,false],[9n,59928n,175n,true],[16n,240768n,49n,false]];
function Hscaled(k,P){const p=den*P;return m(exp.reduce((s,[b,c,d,t])=>s+c*(den/d)*(t?k:1n)*pow(b,k,p),0n),p)/den}

const assert=(a,msg)=>{if(!a)throw Error(msg)};
let checks=0,branchChecks=0,crit=0;
for(let p=11;p<=3600;p++)if(prime(p)){
 const z=scan(BigInt(p));branchChecks+=p-1;crit+=z.crit.length;
 assert(z.crit.every(([,q])=>q!==0),["small degenerate branch",p]);
 assert(!z.crit.some(([r])=>r===(p===13||p===3391?1:0)),["regular base",p]);
}
for(const p of [11n,13n,17n,29n,41n,59n,61n,97n,3391n]){
 const M=p-1n,r=p===13n||p===3391n?1n:0n,N=p===3391n?p:p*p;
 const seen=new Set();
 for(let x=0n;x<N;x++){seen.add(Hscaled(r+M*x,N));checks++}
 assert(BigInt(seen.size)===N,["regular",p]);
}
for(const [pn,rn,a] of [[13,0,4],[13,6,4],[29,3,3],[59,21,3],[3391,0,2]]){
 const p=BigInt(pn),r=BigInt(rn),M=p-1n,N=p**BigInt(a-1),P=N*p;
 const [,q]=scan(p).crit.find(([s])=>s===rn),c=M*BigInt(q)%p,distinct=new Map();
 for(let x=0n;x<N;x++){
  const n=Hscaled(r+M*x,P);distinct.set(n,(distinct.get(n)??0)+1);checks++;
 }
 const centers=[...distinct.keys()].filter(x=>distinct.get(x)%2);
 assert(centers.length===1,["center",pn,rn]);
 const expected=new Map(),t=centers[0];
 for(let y=0n;y<N;y++){
  const z=m(t+p*c*y*y,P);expected.set(z,(expected.get(z)??0)+1);
 }
 assert(expected.size===distinct.size&&[...expected].every(([z,n])=>distinct.get(z)===n),["square",pn,rn]);
 if(p===13n&&r===0n){
  const s=[...new Set([...distinct.keys()].map(x=>Number(x%169n)))].sort((x,y)=>x-y);
  assert(s.join()==="0,65,78,104,117,130,156","first fold");
 }
}
assert(Hscaled(12n,24n)===23n,"combined pin");
console.log({checks,branchChecks,crit});

```
