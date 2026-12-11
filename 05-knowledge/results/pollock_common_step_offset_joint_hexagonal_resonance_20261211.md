# Pollock's common-step screens have a hexagonal three-offset resonance

2026-12-11 · nemenyi · square divisibility × marked arithmetic triples × hexagonal norm

In the [balanced Pollock bank](pollock_balanced_witness_common_step_square_congruence_20261211.md), index-sum offsets \(s\) give a necessary prime-power test for a common step \(p^e\). Different offsets do **not** give independent tests. Outside a finite set of primes for any fixed offset bank, two charts spaced by ten get a joint density \(p^{-3e}\) instead of the generic \(0\) or \(2p^{-4e}\). Three distinct charts can pass together only if they are an arithmetic progression with gap **five**. Four cannot pass at the same good prime. This is an exact law for necessary congruence screens, not a density theorem for actual shared-step representations or an existence result for Pollock.

The arithmetic forms echo the [mod-9 Singer insertion-cycle calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796982382145809), where two-arrow independence fails on a triple, and the [Paley overlap note's hexagonal lattice](https://github.com/eliottcassidy2000/math/blob/32ed2405eb42d0892de009b45479f176aab76bb4/05-knowledge/results/littlewood_paley_triangle_decomposition_overlap_20261211.md). Here the hexagonal norm emerges without importing either theorem. The distinction between integral and modular phase in [the trit winding calculation](shannon_rule30_order15_integral_winding_entropy_20261211.md) suggests keeping the actual offset gaps, not just their residues.

## The complete local intersection table

For an index sum \(S=5m+s\) and \(N=5T(m)+md\), divide the previous cubic mark by 5 and write
\[
E_s(m,d)=150md-75m^2s-15ms^2+25s-s^3 .
\]
At primes \(p>5\) the common-step screen \(p^{2e}\mid E_s\) is equivalent to the undivided one. Fix a finite bank of distinct offsets \(s\le0\), and take a prime that avoids the following nonzero integer factors: \(s(25-s^2)\), all offset differences, all \(s^2+st+t^2-25\), all \(3(100-(s-t)^2)\), and, for triples \(s<t<u\), \(s+t+u\) and \((t-s)^2+(t-s)(u-t)+(u-t)^2-75\). These exclusions are finite, even when some factors vanish identically (those cases are below). Write \(h=p^{2e}\), and sample \((m,d)\) uniformly modulo \(h\). The table gives **the number of pairs out of \(h^2\)** passing all selected charts:

| selected offsets | passing pairs |
|:---|:---|
| one \(s\ne0,-5\) | \(h(1-1/p)\) |
| one \(s=0\) or \(-5\) | \(h[1+2e(1-1/p)]\) |
| pair \(\{0,-5\}\) | \(h+1\) |
| other pair with gap 10 | \(p^e\) |
| other pair with nonzero \(D=3(100-(s-t)^2)\) | \(1+(\frac{D}{p})\) |
| triple with both gaps 5 | 1 |
| every other triple, or any four distinct offsets | 0 |

For a singleton of nonzero constant part, \(m\) must be a unit and then \(d\) is fixed. Otherwise \(E_s=m(150d-75ms-15s^2)\), a product whose factors are independent uniform residues by the affine change in \(d\). The allowed factor valuations give the second row.

For a pair other than \(\{0,-5\}\), some constant term is nonzero, so \(m\) is a unit. Two \(d\) prescriptions coincide precisely when
\[
3(10m+s+t)^2+(s-t)^2-100\equiv0\pmod h .
\]
This follows by dividing their difference by \(s-t\) and completing the square. The quadratic has no root at \(m=0\) modulo a good prime: the integer \(s^2+st+t^2-25\) vanishes for nonpositive distinct \(s,t\) only at \(\{0,-5\}\). Indeed \(a^2+ab+b^2\equiv0\bmod5\) implies \(5\mid a,b\), since \(-3\) is a nonsquare modulo 5 (also immediate from the four possible nonzero ratios); apply this to \(a=-s,b=-t\) and divide the norm by 25. In the nondegenerate case each simple root modulo \(p\) uniquely lifts, and the number of roots equals \(1+(\frac{D}{p})\). At gap ten the condition is a square, requiring exactly one residue of \(m\) modulo \(p^e\), so gives \(p^e\) residues modulo \(h\) and one \(d\) for each. At \(\{0,-5\}\), subtracting the two equations gives \(375m(m-1)\equiv0\bmod h\). At \(m=0\) all \(d\)'s work; at \(m=1\) exactly one does.

For three distinct roots \(s,t,u\), consider the cubic in the offset variable \(X\):
\[
E_X(m,d)=-X^3-15mX^2+(25-75m^2)X+150md .
\]
Because the offsets are pairwise distinct modulo \(p\), the Vandermonde matrix is invertible modulo \(h\); the cubic must equal \(-(X-s)(X-t)(X-u)\) over this ring. Its coefficients force
\[
s+t+u=-15m,\qquad
(s+t+u)^2=3(25+st+su+tu)\pmod h.
\]
With positive ordered gaps \(a=t-s,b=u-t\), the second condition is the hexagonal norm \(a^2+ab+b^2=75\) modulo \(h\). At a good prime it can hold only when the integer equality holds. Reduction modulo 5 gives \(5\mid a,b\), and the normalized positive gap pair has norm 3, forcing \(a=b=5\). Conversely the norm identity ensures the first two coefficients match at \(m=-(s+t+u)/15\); this \(m\) is a unit, and the constant coefficient then fixes one \(d\). Four distinct roots modulo the prime are impossible for the cubic.

## From local tests to a limiting joint law

In a dyadic thin bank, \(m\asymp Y\) and \(d\asymp Y^{2/3}\) are equidistributed at each fixed modulus. The same is true at primes coprime to any fixed progression modulus used to restrict the bank. The Chinese remainder theorem makes the tables at a fixed finite set of these primes independent. Inclusion–exclusion in the offset bank gives the exact local distribution of the entire set of passing charts, not only its expected size. This extends to the limiting distribution of good passing primes up to the physical step cap \(C\sqrt Y\): the previous square-modulus bound applied to any one chart, and then unioned over the finitely many charts, controls the probability of any passing prime beyond \(Q\) by \(O((1+\log Q)^2/Q+Y^{-1/6})\). Thus there is no lost probability at large primes. The result separates true chart dependence from the weaker observation that each individual chart is unlikely to have a large common step.

## Replay

The code verifies 4,736 exact modular intersections by a direct screen scan and a subset sum transform, including fourth powers at 7.

~~~js
const chk=(x,m)=>{if(!x)throw Error(m)};
const C=s=>s*(25-s*s);
const disc=(s,t)=>3*(100-(s-t)**2);
const E=(s,m,d)=>150*m*d-75*m*m*s-15*m*s*s+C(s);
const mod=(a,p)=>((a%p)+p)%p;
function good(L,p){
 if(p<=5)return false;
 const ok=z=>!z||z%p!==0;
 for(const s of L)if(!ok(C(s)))return false;
 for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
  const [s,t]=[L[i],L[j]];
  if(!ok(t-s)||!ok(disc(s,t))||!ok(s*s+s*t+t*t-25))return false;
  for(let k=j+1;k<L.length;k++){
   const u=L[k],a=t-s,b=u-t;
   if(!ok(a*a+a*b+b*b-75)||!ok(s+t+u))return false;
  }
 }
 return true;
}
function predict(L,p,e){
 const h=p**(2*e);
 if(L.length===1)return C(L[0])?(h-h/p):h+2*e*(h-h/p);
 if(L.length===2){
  const [s,t]=L;
  if(s===-5&&t===0)return h+1;
  const D=disc(s,t);
  if(!D)return p**e;
  for(let x=1;x<p;x++)if(mod(x*x-D,p)===0)return 2;
  return 0;
 }
 if(L.length===3)return Number(L[1]-L[0]===5&&L[2]-L[1]===5);
 return 0;
}
const sets=[];
function gen(z,p){
 if(z.length)sets.push(z);
 if(z.length>=4)return;
 for(let i=p;i<=0;i++)gen([...z,i],i+1);
}
gen([],-12);
let verified=0;
for(const p of [7,11,13,17,19,23,29,31,37]){
 const h=p*p, tally=new Uint32Array(1<<13);
 for(let m=0;m<h;m++)for(let d=0;d<h;d++){
  let q=0;for(let s=-12;s<=0;s++)if(E(s,m,d)%h===0)q|=1<<(s+12);
  tally[q]++;
 }
 for(let j=0;j<13;j++)for(let m=0;m<tally.length;m++)if(!(m>>j&1))tally[m]+=tally[m|(1<<j)];
 for(const L of sets)if(good(L,p)){
  const mask=L.reduce((m,s)=>m|(1<<(s+12)),0);
  chk(tally[mask]===predict(L,p,1),"joint pair or triple");
  verified++;
 }
}
for(const p of [7])for(const L of [[-11,-1],[-11,-6,-1],[-5,0],[-8,-3],[-3],[-5]])if(good(L,p)){
 const h=p**4;let count=0;
 for(let m=0;m<h;m++)for(let d=0;d<h;d++)if(L.every(s=>E(s,m,d)%h===0))count++;
 chk(count===predict(L,p,2),"fourth power");verified++;
}
console.log({verified});
~~~
