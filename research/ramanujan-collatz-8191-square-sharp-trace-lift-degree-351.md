# At 8191² the raw Pell trace drifts; its sharp normalized lift has degree 351

The [degree-39 unsigned trace](https://github.com/eliottcassidy2000/math/blob/dd96da3805ae1e85a96d9fc3a450e605970dbe6b/research/collatz-twenty-odd-8191-unsigned-trace-next-five-adic-digit.md) already reads the next digit of c/5 on the marked 29-step Pell rays. Raising 8191's precision does not add another 5-adic phase. But it is possible to lift the trace itself to 8191² with actual phase constancy, not just phase constancy after reduction. **The least degree preserving the original mod-8191 trace values is 351.**

Use p=8191, D=20945872230, N=4837154307850, s=4X²−2N. Write τ=V² and τ'=V'², with ττ'=N², and set (L_j(s)=τ^j+τ'^j), monic of degree j≥1 from the trace recurrence. For the 195-point board mod p we have α=τ^195, β=τ'^195, α+β=c=6620, αβ=N^390=7205 mod p. In particular Δ=(α−β)²=6494 mod p is nonzero. The monic board polynomial is M=L₁₉₅−c. All marked orientations have the same board as in the mod-p replay.

## Why the degree-39 lift fails on the nose

Modulo p², a step of 195 **marked** indices multiplies the Pell point by (1,30683486) in (1,√D) coordinates. The second component is 3746p, not 0. Each of the five residue values of L₃₉ has nonzero discriminant (L_{39}^2-4N^{78}) mod p; in increasing residue order the discriminants are 732,572,3124,3447,5452. The trace changes in a 195-index step by a nonzero multiple of p: from the binomial expansion it is proportional to (78(V^{78}-V'^{78})) mod p. It therefore visits **all p lifts** of a given trace value at a fixed marked phase mod 195. The same applies to the raw s-value: if it did not drift then neither could its polynomial trace. Consequently all p lifts of each mod-p s on the board actually occur. The two old character bits still work by reducing the trace mod p, but a raw L₃₉ value mod p² is not a five-valued scalar.

## Exact minimum degree for a normalized lift

For a polynomial F over Z/p² preserving the L₃₉ values mod p on the board, its reduction has the form F̄=L₃₉+M H. To be constant on all p lifts of each board point requires F̄'=0 at all those points. On the board,
`H = −L′₃₉/M′ = (2N⁷⁸ L₁₅₆ − cL₃₉)/(5Δ)`.
For the identity, differentiate τ+τ'=s holding ττ' fixed, giving (L'_j=j(τ^j-τ'^j)/(τ-τ')). Then (N^{78}L_{156}=ατ'^{39}+βτ^{39}); substitution gives the quotient. Nonzero Δ also rules out s with τ=τ' on this board. The displayed H has degree exactly 156 and is the unique representative modulo the degree-195 polynomial M. Hence any admissible F has degree at least 195+156=351.

For existence, lift (L_{39}+MH) coefficientwise. It is already constant on each mod-p s fiber modulo p² by the vanishing derivative. At the 195 distinct s representatives, correct the residue to the ordinary integer representative of (L_{39}(s)) by adding p times a polynomial of degree ≤194 (interpolate the discrepancy divided by p). This keeps degree 351 and makes its image **exactly the same five trace values** modulo p². The lower bound is for preserving those mod-p trace values, not for arbitrary alternate labels or general circuits.

Neither the new lift nor any amount of p-adic precision adds a second five-adic exponent digit on the marked rays. The signed orbit order at pʳ is (195p^{r-1}) for r≥1: at p² the increment above is nonzero, and the usual binomial expansion lifts its order by p at each step. Thus fixing the full point at any finite precision fixes a class mod 5 but leaves all five finer classes mod 25, since (p≠5).

## Short replay

Use `cfUnit,pow,D,N,S` from the [original trace replay](https://github.com/eliottcassidy2000/math/blob/dd96da3805ae1e85a96d9fc3a450e605970dbe6b/research/collatz-twenty-odd-8191-unsigned-trace-next-five-adic-digit.md) (the large raw character-pair scan is not needed).
```js
const p0=8191n,K0=p0*p0;
const eu=cfUnit(144726n,D,K0);
if(pow(eu,585n,K0).join()!=="1,30683486"||
   pow(eu,24576n*195n,K0).join()!=="1,30683486")throw Error("unit lift");
const [,x]=S[0][0],s0=mod(4n*BigInt(x)**2n-2n*N,p0);
let a=2n,b=s0;
for(let i=1;i<195;i++)[a,b]=[b,mod(s0*b-N*N*a,p0)];
const c=b,np=pow([N,0n],390n,p0)[0],n78=pow([N,0n],78n,p0)[0];
if(c!==6620n||np!==7205n||n78!==4401n||mod(c*c-4n*np,p0)!==6494n)throw Error("board");
if([714n,2263n,2392n,4602n,6411n].map(x=>mod(x*x-4n*n78,p0)).join()!=="732,572,3124,3447,5452")throw Error("trace drift");
```
