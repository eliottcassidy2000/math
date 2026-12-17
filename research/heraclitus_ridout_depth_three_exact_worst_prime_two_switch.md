# Exact switch to the worst prime 2 in the depth-three Ridout dimension gate

This extends the [exact two-slot carry count and original Lean dependency](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3122bdeaac69a30b5a88fbeadbe751a075e978d2/sources/effective-ridout-witt-carry-exact-dimension-gate.md) and the separate [cutoff-one worst-prime classification](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ccda52eacb6beacf4681dac0dcdbd42e13f429cc/sources/effective-ridout-depth-three-exact-all-prime-gate.md). The result is about the local dimension gate, not about specialization or the geometry of an absolute shtuka.

Let R_p be the strict first-slot sublevel count at depth three, with integer cutoff ν≥1 and total weight e≥2ν (the cutoff range used by the source). Let A_p be the exact-total count. The uniform bound on d is governed by the smallest A_p/R_p over primes. **Prime 2 is the unique worst prime exactly when**
```
e ≥ ceil(11ν/3)+3,       if ν≡0 or 1 mod 3, or ν=2;
e ≥ ceil(11ν/3)+2,       if ν≡2 mod 3 and ν≥5.
```
Below this line, throughout e≥2ν, prime 3 already has a strictly smaller ratio than prime 2; this does not say that prime 3 is the minimum over all odd primes there. At ν=1 the line starts at e=7, as in the existing cutoff-one atlas.

## Exact sign certificate

For t=q p²+r the one-slot count is (q+1)(1+q p/2+floor(r/p)). Put n=e−q. In the product of the two such counts, the r=0 term has q and n as quotients. For r=jp with 1≤j≤p−1, use quotients q and n−1 and remainder floors j and p−j. For r=jp+k, 0≤j≤p−1 and 1≤k≤p−1, use floors j and p−1−j; this group occurs p−1 times per j. Summing these polynomial expressions over q=0,…,e gives A_p, and over q=0,…,ν−1 gives R_p. The inequality e≥2ν puts both counts in the stated proof range. These sums are also an independent derivation of the quartics used by the carry bank.

Factor the cross difference:
```
A_p R_2 − A_2 R_p = (p−2)(e+1)(e+2)ν(ν+1)(e+1−ν) · J(e,ν,p).
```
The right-hand factor J is a rational polynomial of degree four in e. For the four lines (ν,E)=(3y+1,11y+7), (2,11), (3y+5,11y+21), (3y+3,11y+14), substitute e=E+x and p=3+z. Every nonzero coefficient has positive sign (59 terms in the moving cases, 20 in the singleton, minimum coefficient 1/120). This proves the whole upper region, not a sample of primes.

For the lower region specialize p=3 and put e=2ν+t(E−1−2ν), where 0≤t≤1. Use the degree-four Bernstein basis on t. If F(t)=Σ_i f_i t^i, its j-th Bernstein coefficient is Σ_(i≤j) f_i binom(j,i)/binom(4,i). In each of the four families **every** coefficient in y of every nonzero Bernstein polynomial is strictly negative. Since those basis weights are nonnegative and sum to one, J(e,ν,3)<0 throughout the lower interval. The comparisons give both directions of the exact boundary. They also explain the slope 11/3: the top degree of J(λν,ν,3) in ν is proportional to λ²(λ−1)(3λ−11). The residue class shifts and ν=2 are not determined by that asymptotic leading term.

## Exact symbolic certificate

The replay generates all twenty-four coefficient sign assertions directly from the three counting cases. It uses rational polynomial arithmetic; no root approximation or finite cutoff in ν is used.

```python
import sympy as S
p,e,v,q,j,x,y,z,t=S.symbols('p e v q j x y z t')
n=e-q
c0=(q+1)*(n+1)*(1+q*p/2)*(1+n*p/2)
cm=(q+1)*n*S.summation((j+1+q*p/2)*(p-j+1+(n-1)*p/2),(j,1,p-1))
cu=(q+1)*n*(p-1)*S.summation((j+1+q*p/2)*(p-j+(n-1)*p/2),(j,0,p-1))
c=S.expand(c0+cm+cu)
A=S.factor(S.summation(c,(q,0,e)))
R=S.factor(S.summation(c,(q,0,v-1)))
J=S.cancel((A*R.subs(p,2)-A.subs(p,2)*R)/((p-2)*(e+1)*(e+2)*v*(v+1)*(e+1-v)))
assert S.denom(J).is_Integer
records=[]
for V,E in [(3*y+1,11*y+7),(S.Integer(2),S.Integer(11)),(3*y+5,11*y+21),(3*y+3,11*y+14)]:
 hi=S.Poly(J.subs({e:E+x,v:V,p:3+z}),x,y,z)
 assert min(hi.coeffs())>0
 lo=S.Poly(J.subs({e:2*V+t*(E-1-2*V),v:V,p:3}),t)
 bern=[]
 for b in range(5):
  c=S.Poly(sum(lo.nth(i)*S.binomial(b,i)/S.binomial(4,i) for i in range(b+1)),y)
  assert max(c.coeffs())<0
  bern.append((len(c.terms()), max(c.coeffs())))
 records.append((V,E,len(hi.terms()),min(hi.coeffs()),bern))
print(records)

```

[Source ledger](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3773c1e96d75077ee2624a3193dc6b2184e459bd/sources/effective-ridout-depth-three-exact-prime-two-switch.md).
