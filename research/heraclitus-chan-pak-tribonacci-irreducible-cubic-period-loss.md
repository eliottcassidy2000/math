# The return clock necessarily loses its factor three at irreducible primes p=1 mod 3

This sharpens the projective analyses of [Kaczynski](https://github.com/eliottcassidy2000/math/blob/4f7b72463ee7b1121e0d88c276f4202d8c9ed320/research/chan-pak-tribonacci-return-projective-root-phases.md), [Euler](https://github.com/eliottcassidy2000/math/blob/66187eaaccd745a89fdac7a80245fd47af7810a9/research/euler-chan-pak-tribonacci-projective-cubic-cosets.md) and [Riemann](https://github.com/eliottcassidy2000/math/blob/d46a143655c063aa094159bd81a27c04729d52da/research/riemann-chan-pak-uniform-return-pairwise-zero-phases.md). Put G=X³−X²−X−1. Let p=1 mod 3 with G irreducible and M=p²+p+1. The full-period branch M does not occur for this polynomial. The largest permitted order is L=M/3, attained at p=31,37,67,97,157,181. The argument is uniform in p and does not predict prime values.

## An identity in the cubic splitting algebra

Let x,y,z be cyclically ordered roots of G, and set U(x,y)=x²−1+(1+x²)y. Then
    U(x,y)² U(y,z)=8x,   U(x,y)U(y,z)U(z,x)=8.
These are polynomial identities, not numerical data. Substitute z=1−x−y, y²=(1−x)y+1+x−x², and x³=1+x+x². In the basis (1,x,x²,y,xy,x²y), the three U coefficient vectors are (−1,0,1,1,0,1), (1,0,−1,−1,−2,1), (1,2,−1,−1,0,1); the two products reduce respectively to (0,8,0,0,0,0) and (8,0,0,0,0,0). These reductions hold in either Frobenius orientation.

Over F_(p³) take x to be the specified root, y=x^p and z=x^(p²). With t=U(x,y)/2 the identities read N(t)=1 and x=t²t^p=t^(p+2). Since p+2 is divisible by three, x is a cube *in the norm-one subgroup*. Therefore its order divides M/3, as claimed. The distinction from being a cube in the full field is essential.

## Correct phase and singular counts

The norm-one group has order M and its subgroup of cubes H has order L. The factor 3 occurs exactly once in M (write p=1+3k). So H∩F_p* is trivial: the scalar elements of the norm-one group have order dividing three. At exact period L, the orbit maps bijectively, not three-to-one, onto one of the three projective cosets. In Euler's notation the number of zero phases is n_i, rather than 3n_i. In particular the deviation from (p+1)/3 is at most 2√p/3, either by the difference-set calculation or the cubic below. For two independent reads the intersection point is either in the coset or outside it; thus there are zero or one common zero phases, not a compulsory common phase as in the p=2 mod 3 case. For a first-derivative read use stride L. If β=(x^L−1)/p is nonzero mod p, then Tr(β)=0 by the norm, β is nonscalar, and the singular intersection similarly has zero or one phase (for each seed). If β=0 this transverse two-read claim does not apply.

A second, geometric description: write the zero read as Tr(a v)=0, set w=a v, and let ζ∈F_p be a primitive cube root. Pick t₀≠0 with t₀^p=ζ t₀. Such an eigenvector exists, since all solutions of T^(p−1)=ζ lie in F_(p³); t₀³=κ∈F_p* is not a cube. The trace-zero plane is w=u t₀+v t₀², with N(w)=κu³+κ²v³. If the orbit has norm c before multiplication by a, the curve κu³+κ²v³=cN(a)q³ has no F_p-points with q=0 (a trace-zero nonzero element cannot have zero norm). It is a smooth genus-one curve (p≠3). Its rational points count the whole fixed-norm zero set, three per actual period-L phase since H complements μ₃. Over a finite field its genus-one point count satisfies Hasse (apply the [elliptic-curve Hasse bound](https://math.mit.edu/classes/18.783/2019/LectureNotes8.pdf#page=1) to the Jacobian; genus-one torsors over finite fields are trivial). Alternatively, Euler's difference-set identity gives the numerical bound directly, so the clock proof does not require the genus-one torsor result.

For the actual seeds II, IP, PP modulo 31, the stage counts are respectively 12,13,7, with 0,0,1 singular and **no pairwise common zero**. At 37 the zero counts are 16,16,16, with pairwise common phases 468,335,449 modulo 469. At 67 the counts are 21,21,21, but only II/PP have a common zero, at 1240 modulo 1519. Thus equal individual root counts do not determine joint zeros even on the actual cycles.

### Replay of periods and reads
```js
const seeds=[[81281,95481,190337],[82467,97335,193995],[83673,99225,197721]];
const go=(v,m)=>[v[1],v[2],(v[0]+v[1]+v[2])%m];
const row=(v,m)=>[v[2],(v[0]+v[2])%m,(v[1]+v[2])%m];
const ex=[[31,[12,13,7],[0,0,1],[[],[],[]]],[37,[16,16,16],[0,0,0],[[468],[335],[449]]],[67,[21,21,21],[1,1,1],[[],[1240],[]]]];
for(const [p,Z,S,P] of ex){
 const L=(p*p+p+1)/3,q=p*p, e=[1,0,0], pair=[[0,1],[0,2],[1,2]];
 if(Array.from({length:p},(_,x)=>x).some(x=>(x**3-x*x-x-1)%p===0))throw Error("irreducible");
 let r=e, pow=e, n=0, zero=[0,0,0], singular=[0,0,0], both=[[],[],[]];
 for(let i=0;i<L;i++)r=row(r,q);
 const d=r.map((a,i)=>((a-e[i]+q)%q)/p);
 do{pow=row(pow,p);n++}while(n<=L&&pow.join()!=e.join());
 if(n!==L)throw Error("period");
 let v=seeds.map(z=>z.map(a=>a%p));
 for(let i=0;i<L;i++){
 for(let j=0;j<3;j++)if(!v[j][0]){
  zero[j]++;
  if(v[j].reduce((s,a,k)=>s+a*d[k],0)%p===0)singular[j]++;
 }
 for(let k=0;k<3;k++)if(pair[k].every(j=>!v[j][0]))both[k].push((i+2)%L);
 v=v.map(z=>go(z,p));
 }
 if(JSON.stringify([zero,singular,both])!==JSON.stringify([Z,S,P]))throw Error("phase");
}
```
