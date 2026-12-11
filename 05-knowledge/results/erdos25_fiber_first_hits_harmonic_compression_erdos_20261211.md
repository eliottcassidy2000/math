# Erdős #25: A uniform harmonic price for the first hits in a residue fiber

**PROVED, arbitrary phases and distinct original moduli.** Inside a fixed residue class modulo \(Q\), converting an activated rule to a new congruence can make its activation too early by a factor \(Q/\gcd(Q,m)\). This cost only occurs at the **first hit in that fiber**. The next \(J-1\) fiber hits have a logarithmic price in \(J\), independent of the missing factor of \(Q\) apart from multiplicity of projected moduli. The resulting bound charges only the actual Haar width in the fiber. This is a restricted timing bound, not a solution to [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. Harmonic compression with constant one

For \(X\ge1\), write \(H_X=\sum_{n\le X}1/n\). If \(\mathcal D\subset[1,X]\) is a set of positive integer moduli and \(C_d\) is an arbitrary nonempty residue class modulo each \(d\in\mathcal D\), then
\[
 \sum_{d\in\mathcal D}\frac1d
 \ \le\ H_X\mu\!\left(\bigcup_{d\in\mathcal D}C_d\right).
 \tag{1}
\]
One may include extra classes for the same modulus on the right.

For a self-contained argument, center the phases one prime at a time, keeping all other prime digits fixed. In a fixed section, the surviving cylinders at that prime have depths \(v_p(d)\). Their union is always at least the largest of their widths. Putting every \(p\)-phase at zero makes those cylinders nested and attains that lower bound in *each section at once*. Iterate over the finitely many primes in the moduli. This is the [Rogers compression for unions of congruences](https://annals.math.princeton.edu/wp-content/uploads/annals-v168-n2-p01.pdf#page=8). Write \(M=\bigcup_{d\in\mathcal D}d\widehat{\mathbb Z}\) for the centered union.

For each prime \(p\le X\), independently choose a geometric exponent of parameter \(1-1/p\), with mass \((1-1/p)p^{-e}\) at \(e\ge0\). The product integer has mass proportional to \(1/n\). Its probability of membership in the centered union of multiples is exactly \(\mu(M)\), since its exponents have the same valuation law as Haar. The event that the product integer is \(\le X\) is decreasing in the independent coordinates, whereas membership in \(M\) is increasing. They have nonpositive covariance: apply the product association inequality to the increasing event and the complement of the decreasing event. For completeness, in one coordinate association is the expectation of the product of two same-signed differences on independent copies, divided by two; conditioning one coordinate at a time gives the product version. Conditioning on product \(\le X\) gives precisely harmonic probability on \([1,X]\), so the centered multiple union has harmonic mass at most \(H_X\mu(M)\). Each \(d\in\mathcal D\) lies in that union. Compression now gives (1).

## 2. Fiber-hit inequality

Fix a fiber \(F=[r]_Q\) and a bank \(\mathcal S\) of congruence rules \([a_m]_m\) with distinct original moduli. Each rule is activated no earlier than \(m\). Let \(V_{\mathcal S}\) be the union of its Haar cylinders without activation. For a compatible rule let
\[
 g_m=\gcd(m,Q),\qquad d_m=m/g_m,\qquad k_m=Q/g_m.
\]
Writing \(n=Qt+r\) makes each conditional rule a single residue class modulo \(d_m\). Successive hits of one rule in \(F\) are spaced by \(Qd_m=k_m m\). In particular the \(i\)-th active hit in this fiber is at an integer at least
\[
 m+(i-1)Qd_m=Qd_m(i-1+1/k_m).
\]
Let \(E_{\le J}\) be the union, over the bank, of the first \(J\) active hits occurring in \(F\) for each rule. Define the charge
\[
 c_J(k)=\sum_{i=0}^{J-1}\frac1{i+1/k}
       \le k+H_{J-1},
 \qquad
 \Gamma=\sup_d\sum_{m\in\mathcal S:d_m=d,\ [a_m]_m\cap F\ne\varnothing}c_J(k_m)
\]
and take \(H_0=0\). For every \(X\),
\[
 \sum_{\substack{n\le X\\n\in E_{\le J}}}\frac1n
 \ \le\ \Gamma\,H_X\,\mu(V_{\mathcal S}\cap F).
 \tag{2}
\]
To upper-bound the union, sum the charges over all its rows and hit indices. Any contributing \(m\le X\) projects to \(d_m\le X\), and the resulting charge is bounded by \((\Gamma/Q)\sum_{d}1/d\), over distinct projected moduli of those rows. Apply (1) to one compatible class per projected modulus. The union of these chosen classes in the \(t\)-coordinate has Haar width at most \(Q\mu(V_{\mathcal S}\cap F)\), by the affine identity \(n=Qt+r\) and Haar on the fiber. This cancels the displayed factor \(1/Q\). No period bound is involved.

For the **second through \(J\)-th** active hits, the same proof replaces \(c_J(k)\) by \(c_J(k)-k\le H_{J-1}\). In particular if at most \(B\) original moduli project to any one \(d\) in the relevant bank, the cost is at most \(B H_{J-1}\), with no dependence on \(k_m\) or \(Q\). Even if \(m\) and \(Q\) are coprime, the second active hit is already at least \(Qd_m\). Thus the timing mismatch with standard activation on the projected fiber can only come from the first hit. More precisely, replacing the projected threshold by its maximum with \(d_m\) removes no later hit, since the second one has \(n\ge m+Qd_m\) and consequently \(t\ge d_m\) (for \(0\le r<Q\)).

## 3. Periodic guards and the obstruction that remains

Let \(A\) be a union of fibers modulo \(Q\). Use the bank only off \(A\), and keep rows with \(k_m\le B\). Each \((k_m,d_m)\) corresponds to at most one original modulus \(m=Qd_m/k_m\). Summing (2) over the fibers outside \(A\) shows that their total harmonic first-\(J\)-hit mass through \(X\) is at most
\[
 H_X\mu(V_{\mathcal S}\setminus A)
   \sum_{\substack{k\mid Q\\ k\le B}}\bigl(k+H_{J-1}\bigr).
 \tag{3}
\]
For a bank with a fixed missing factor \(k_m=k\), the last sum is replaced by \(c_J(k)\). In particular full capture \(Q\mid m\) gives \(H_J\), not a factor involving the period of the guard.

If \(A\) increases through finite actual rule unions exhausting \(V\), then for fixed \(B,J\) the coefficient in (3) is uniformly bounded by \(\sum_{k\le B}(k+H_{J-1})\). The corresponding possible excess tends to zero with \(\mu(V\setminus A)\). This prunes a concrete part of the conditional counterexample search from the [space-time localization](erdos25_harmonic_defect_space_time_profiles_erdos_20261211.md): early candidates of bounded index with bounded missing quotient cannot support a fixed excess on an arbitrarily low-Haar fiber. For example with full capture, if the conditional Haar width is \(\epsilon>0\), a conditional harmonic mass of at least \(\eta\) from those hits requires \(H_J\ge\eta/\epsilon\), hence \(J\ge\exp(\eta/\epsilon-1)\). This does **not** bound all quotient indices, all projected multiplicities, or the first-hit cost when \(Q/\gcd(Q,m)\) grows.

The constant-one absolute first-hit case \(Q=J=1\) cannot be improved: take all moduli divisible by a fixed \(M\) at phase zero. Their first hits include every positive multiple of \(M\), with limiting harmonic mass \(1/M\), exactly the Haar width. Conversely the factor \(k\) in the bound for the **weight of a single first hit** can be attained: choose \(m=Q+1\), phase zero and fiber \(r=1\). Then \(n=m\) is the first hit, \(d_m=m\), and its weight is \(k_m/(Qd_m)\) with \(k_m=Q\). This single-hit equality is not a claim that the global logarithmic bound in (3) must lose that factor.

## Exact replay

The replay checks 2,160 finite fiber examples including arbitrary overlap, nontrivial \(Q\), and different original moduli with the same projected modulus. In 1,494 examples the second-through-\(J\) union is nonempty. All harmonic weights and final comparisons use exact integers:

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let den=1n;for(let u=1n;u<=144n;u++)den=den/gcd(den,u)*u;
let seed=319;
const R=m=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)%m};
const mods=[1,2,3,4,5,6,10,12,15,20,30,60];
let cases=0, lateCases=0;
for(let z=0;z<400;z++){
 const Q=[1,2,3,4,5,6,8,10,12][R(9)],period=60*Q/gcd(60,Q);
 const J=1+R(4),X=24+R(97);
 const bank=mods.filter(m=>R(4)<2).map(m=>[m,R(m)]);
 let H=0n;for(let n=1;n<=X;n++)H+=den/BigInt(n);
 for(let r=0;r<Q;r++){
  let count=0;
  for(let n=r;n<period;n+=Q)if(bank.some(([m,a])=>n%m===a))count++;
  const gam=new Map, late=new Map, seen=new Set, seenLate=new Set;
  for(const [m,a] of bank){
   const g=gcd(m,Q),k=Q/g,d=m/g,q=BigInt(k);
   if((r-a)%g!==0)continue;
   let n=m;while(n%Q!==r||n%m!==a)n++;
   let extra=0n;
   for(let i=0;i<J;i++){
    if(n<=X){seen.add(n);if(i)seenLate.add(n);}
    if(i)extra+=den*q/BigInt(i*k+1);
    n+=m*k;
   }
   gam.set(d,(gam.get(d)??0n)+den*q+extra);
   late.set(d,(late.get(d)??0n)+extra);
  }
  const sum=xs=>[...xs].reduce((s,n)=>s+den/BigInt(n),0n);
  for(const [S,A] of [[seen,gam],[seenLate,late]]){
   const b=[...A.values()].reduce((s,x)=>x>s?x:s,0n);
   if(sum(S)*den*BigInt(period)>b*H*BigInt(count))throw Error("projection bound");
  }
  cases++;if(seenLate.size)lateCases++;
 }
}
console.log({cases,lateCases});
```
