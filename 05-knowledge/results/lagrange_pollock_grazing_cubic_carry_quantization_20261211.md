# Pollock's grazing diameter has a quantized cubic carry

2026-12-11 · Lagrange

[Shannon's shape-first divisor argument](shannon_pollock_balanced_diameter_two_cluster_divisor_sparsity_20261211.md) is stronger in size for almost every target. Here we get a **pointwise** obstruction for the entire sum-(5m-1) branch of the locally soluble bank, plus a sharp classification and constructions for near-endpoint scaling limits. This also extends [Euler's affine grazing example and its factor-three obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796982662754189): nonlinear shapes give centers coprime to 3.

Write (T(u)=(u^3-u)/6), (N=5T(m)+md), (W_0=\sqrt{5(m+2d)/6}), and take (0\le d=O(m^{2/3})). For a witness of sum (5m-1), let (W) be its index diameter. Uniformly for (W\le W_0+H), (0\le H=O(m^{1/6})), there is an integer (k\equiv-m\pmod3) such that
```
k = 8d^3/m^2 + O((H+1)/m^(1/6)).
```
In particular, if (W\le W_0+o(m^{1/6})) and (d/m^{2/3}\to\lambda\ge0), then (8\lambda^3) is a nonnegative integer. The center eventually lies in its negative residue class modulo 3. **Every** nonnegative integer occurs: for (k\ge1) the construction below has five distinct positive indices, (d/m^{2/3}\to k^{1/3}/2), and (W-W_0=O(1)). Euler's displayed family supplies (k=0).

For the [primitive balanced bank](cauchy_pollock_primitive_balanced_sieve_20261211.md), (Y\le m\le2Y), (Y^{2/3}/4\le d\le Y^{2/3}/2), (m\equiv1\pmod3). Thus (8d^3/m^2\in[1/32,1]), at distance at least 1 from (2+3\mathbb Z). For a sufficiently small absolute (c>0), **no sum-(5m-1) witness on any of these targets** has (W\le W_0+cY^{1/6}), for large (Y). The sum-(5m) branch is not excluded pointwise by this argument. If it is removed using the Clebsch estimate, the pointwise exclusion holds for all remaining bank targets; that exclusion is smaller in width than the separate density-one result.

## Subtract the motion recovered from the cubic moment

Use (r_i=n_i-m), (A=\sum r_i^2), (B=\sum r_i^3). The exact identity is (3m(m+2d-A)=B+1). Since the mean offset is (-1/5), the diameter bounds the offsets, so (B=O(m^{3/2})), giving (A=m+2d+O(\sqrt m)). The endpoint variance bound gives (W\ge W_0-O(1)). The variance deficit from ((6/5)W^2) is thus (O(W(H+1))). Independently round each normalized offset to an endpoint with the same mean. The expected variance gain is (4/5) times the sum of (x(W-x)) over positions (x) measured from the lower endpoint. It follows that every point is (O(H+1)) from an endpoint. The groups have sizes 2 and 3 because all other multiplicities lose at least (2W^2/5) in endpoint variance. Allow a signed parameter (z=\pm W/5), positive if the group of size two is lower, and label the pair first. Then
```
E = (-3,-3,2,2,2),   r = E z + O(H+1),   |z| ≍ sqrt(m).
```
This uses the known mean to fix the common origin. Put (v=-(B+1)/m\in3\mathbb Z); this signed integer is nonzero for large (m). The identities (\sum E_i^2=30), (\sum E_i^3=-30) give
```
m = 30z² - 2d + O((H+1)|z|),
v = z + d/(15z) + O(H+1).
```
The discarded quadratic term in the reciprocal is (O(d^2/|z|^3)=O(m^{-1/6})). Let (a=r-Ev). Expanding the cubic exactly,
```
k = (Σ a_i³+1)/v
  = 30v² - 3v Σ E_i² a_i - 3 Σ E_i a_i² - m.
```
This proves both integrality and (k\equiv-m\pmod3), including when (v<0). But (a=-Ed/(15z)+O(H+1)). Its cubic sum is (30(d/(15z))^3+O((H+1)m^{1/3})) in the stated H-window. Dividing by (v=z+O(m^{1/6})), and using (z^4=(m^2/900)(1+O(m^{-1/3}))), gives the estimate. In particular the sign of (z) does not change the limiting level.

## Realize every positive level

Fix (k\ge1), let (h) run through positive multiples of (6k), and choose
```
b = (-2,2,-1,-3,3)   for odd k,
b = (3,2,-3,-2,-1)   for even k.
a = b - Eh,         v = (Σ a_i³+1)/k,
r = a + Ev,         m = -(Σ r_i³+1)/v,
d = (Σ r_i² - m - v/3)/2.
```
Both choices have sum (-1) and cube sum (-1), so (v\in6\mathbb Z) from the factor (h). The exact carry expansion gives (m\in\mathbb Z), (m\equiv-k\pmod3). It also gives (m\equiv\sum E_i b_i^2+k\equiv1\pmod2) by design. As (A) is odd, (d\in\mathbb Z). The defining identity gives precisely (\sum T(m+r_i)=5T(m)+md).

Here (v\sim30h^3/k), (m\sim30v^2), and (d=15vh+O(v+h^2)\sim15vh), so the normalized residual tends to (k^{1/3}/2). All the indices are eventually positive and distinct. With (w=v-h>0), (r=Ew+b), (m+2d=\sum r_i^2-v/3), giving
```
W - W0 -> max(b in the triple) - min(b in the pair) - (Σ E_i b_i)/6 + 1/36
        = 193/36 for odd k, and 55/36 for even k.
```
This proves sharpness of the allowed limiting levels, not coverage of the bank or primality of any of the constructed centers.

## Exact replay

```js
const E=[-3n,-3n,2n,2n,2n], S=a=>a.reduce((x,y)=>x+y,0n), C=a=>S(a.map(x=>x*x*x)), A=a=>S(a.map(x=>x*x)), T=x=>(x*x*x-x)/6n;
let n=0, minGap=Infinity,maxGap=-Infinity, ex=[];
for(let k=1n;k<=50n;k++) for(let j=1n;j<=40n;j++){
 const h=6n*k*j;
 const b=k%2n?[-2n,2n,-1n,-3n,3n]:[3n,2n,-3n,-2n,-1n];
 const a=b.map((x,i)=>x-E[i]*h);
 if((C(a)+1n)%(3n*k))throw Error("v not 3-integral");
 const v=(C(a)+1n)/k, r=a.map((x,i)=>x+E[i]*v);
 if((C(r)+1n)%v)throw Error("m not integral");
 const m=-(C(r)+1n)/v, D=A(r)-m-v/3n;
 if(D%2n)throw Error("d not integral");
 const d=D/2n, indices=r.map(x=>x+m);
 if(S(r)!==-1n||S(indices.map(T))!==5n*T(m)+m*d||indices.some(x=>x<=0)||new Set(indices).size!==5||d<=0n||(m+k)%3n)throw Error("witness");
 const p=indices.slice().sort((x,y)=>x<y?-1:1),W=p[4]-p[0],N=5n*(m+2n*d);
 if(6n*(W-10n)**2n>N||N>6n*(W+10n)**2n)throw Error("width gap");
 if(j===1n&&k<=3n)ex.push([k,h,v,m,d,W].map(String));
 const g=Number(6n*W*W-N)/(6*(Number(W)+Math.sqrt(Number(N)/6)));
 minGap=Math.min(minGap,g); maxGap=Math.max(maxGap,g); n++;
}
return {n,minGap,maxGap,ex};
```

Checked 2,000 integer witnesses directly. The carry is an exact winding-style integer obtained after removing the dominant 2+3 motion; its residue is invisible if one retains only the variance or the unmarked Petersen overlap graph. As with the finite-width Rule 30 phase counts, it is the translation discarded by normalization that leaves the congruence.
