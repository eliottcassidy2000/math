# Uniform Pollock balance gaps at every prescribed center via a binary norm

Fix a radius exponent 1/4≤β<1/3 and a constant C>0. For **each** sufficiently large integer center m, consider

    N = 5T(m)+mD/2,    T(x)=(x³−x)/6,    m^(2/3)/2 ≤ D ≤ m^(2/3),
    D ≡ 220 (mod 192·49·121·19·23·47).

The proportion of these defects which admit five positive indices all within sqrt(m)/2+C m^β of m tends to **zero, uniformly for every center**. More precisely the number hit is

    O_ε(m^(4/9+ε) + m^(3β−1/3+ε)).

All of these targets are locally soluble, including in the fixed-sum chart. This is a restriction on the balance window, not on existence of unrestricted representations in [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral). The [earlier average-in-center result](https://github.com/eliottcassidy2000/math/commit/fd640f75e7cd1ca8d55d0413c6c40684f1f81d5f) reaches wider radius exponents on a density-one subset of all center-defect pairs. The new point is a bound at *each given center*, rather than an average.

## 1. Both possible index sums

Write H=sqrt(m), E=m^β, offset sum l, and Q₂=Σr_i², Q₃=Σr_i³. Exact expansion gives (3m²−1)l+3mQ₂+Q₃=3mD. Now |Q₃|≤O(H)Q₂ and 0≤Q₂≤5(H/2+CE)²=(5/4+o(1))m, so l∈{0,−1}. For l=0, the [Clebsch shell theorem](cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md) forces sum of cubes zero and norm Q₂/2=D/2. Here D/2 has the theorem's locally soluble residue class and v₁₁(D/2)=1, excluding every rational line. The cited off-line integer point count gives O_ε(m^(4/9+ε)) possible defects at this center, with no averaging.

## 2. Uniform ranges in the sum-minus-one branch

Initially u=m+D−Q₂=(Q₃+1)/(3m)=O(H), so Q₂=m+O(m^(2/3)). In the radius-R slice with sum −1, every vertex has two +R, two −R and a singleton −1, with squared norm 4R²+1. The variance identity bounds the total convex weight away from the nearest vertex by O(E/H), because the nearest distance is o(H) and all other vertices are Ω(H) away. It follows that the witness is O(E) from that vertex. There are two positive and two negative endpoints and a uniquely small singleton.

Use means h+n/2 and h−n/2, positive half-differences a,b, and singleton −1−4h. All |h|,a,b are O(E). Pairing the leading opposite cubes gives Q₃=O(H²E), hence u=O(E). From
Q₂=n²+2(a²+b²)+20h²+8h+1,
we have n−H=O(m^(1/6)+E²/H)=O(m^(1/6)) throughout the stated β range. Put v=u−h. The exact mismatch formula (m+h)v=h(D−40h²−25h−5)+n(a²−b²) gives |v|=O(Em^(−1/3)+E³/m+E²/H)=O(E²/H), uniformly including zero. There are therefore O(m^(1/6) E³/H) triples (n,h,v) on their respective half- or quarter-integer lattices.

## 3. Count the *integer* binary norm at each triple

Eliminate D before counting a,b, as in the [sharp-radius tangent completion](cauchy_pollock_fixed_center_tangent_factor_sparsity_20261211.md), but do not assume that a specific tangent lane is active. Put P=n+2h and Q=n−2h, the positive integer pair sums in the two opposite directions. They are ≍H. With X=2a, Y=2b, the equation is

    P X² − Q Y² = K,
    K=4[m(h+v)+h(20h²+16h+4)−h n²].                         (1)

For each triple, K is fixed. If K is not integral, there are no witnesses. If K≠0, multiply by P and use Z=PX to obtain Z²−PQY²=PK. There are O_ε(m^ε) solutions in the polynomial-sized box, **uniformly in the variable discriminant**. When PQ is a square, factor the product over the integers. Otherwise Z+√(PQ)Y is an algebraic integer in the maximal order of the real quadratic field. Its ideal has norm |PK|, so there are at most τ(|PK|) possible ideals: a split prime offers e+1 assignments of its valuation e between two primes, an inert or ramified one at most one. Two generators of one ideal differ by a unit. The real absolute values of both embeddings are polynomially bounded, and their product has absolute value at least one. In a real quadratic field the successive positive absolute unit values are uniformly separated in logarithm (a unit with absolute value greater than one has absolute value at least the golden ratio, by its integer trace and norm ±1). Thus at most O(log m) generators per ideal stay in the box. The divisor bound is uniform in |PK|=m^O(1). Each solution fixes the offsets and D. This gives the claimed O_ε(m^(3β−1/3+ε)) contribution.

## 4. All zero norms

If K=0 and v≠0, then h≠0 and 4h divides 4m(4v) after clearing denominators in (1). For fixed v there are O_ε(m^ε) choices of h, and at most one positive n for each h. For each triple, the homogeneous equation gives O(E) pairs (a,b), since each a determines b≥0. This contributes O_ε(E³/H·m^ε). If K=v=0 but h≠0, then n²=m+20h²+16h+4, equivalently 5(2n)²−(20h+8)²=20m+16. The same nonzero norm count in the fixed quadratic field of discriminant 5 yields O_ε(m^ε) pairs (n,h), and O(E) possible (a,b) for each pair. Finally if K=v=h=0, then a=b: O(m^(1/6)E) possibilities. Each of these three exponents is at most 3β−1/3 in the stated range. Together with the fixed-sum contribution this proves the uniform assertion.

The moving-quotient average and this fixed-center proof keep different variables first. Here the center pins the right side of a norm equation: preserving the actual pair sums and clearing the norm denominator is stronger than counting residues. The [marked tournament dictionary](cauchy_a000568_cross_field_dictionary_20261211.md) can carry the singleton, two pairs and their integer moments, but forgetting these marks loses P,Q,v. The result does not convert an ordinary tournament score into a Pollock witness.

## Exact replay of identities

The finite replay exercises every branch of (1), including nonzero mismatch with zero binary norm. It verifies the original tetrahedral sums, not just the norm equations. It is an identity check, not a count proof or a large-center experiment.

~~~js

function run(){
 const seen={flat:0,zero:0,nonzero:0,ordinary:0}, T=n=>(n*n*n-n)/6n;
 const check=(r,m)=>{
  const V=r.reduce((p,t)=>p+t**3n,0n)+1n;if(m<1n||V%(3n*m))return;
  const u=V/(3n*m), S=r.reduce((p,t)=>p+t*t,0n),D=S+u-m;
  if(r.some(t=>t+m<1n)||m*D%2n)return;
  const h4=r[0]+r[1]+r[2]+r[3],v4=4n*u-h4,n2=r[0]+r[1]-r[2]-r[3],a2=r[0]-r[1],b2=r[2]-r[3];
  const P=r[0]+r[1],Q=-r[2]-r[3];
  if(r.reduce((p,t)=>p+T(m+t),0n)!==5n*T(m)+m*D/2n)throw Error("physical witness");
  const K4=m*(h4+v4)+h4*(5n*h4*h4+16n*h4+16n-n2*n2)/4n;
  if(P*a2*a2-Q*b2*b2!==K4)throw Error("binary norm identity");
  if(K4){
   if((P*a2)**2n-P*Q*b2*b2!==P*K4)throw Error("quadratic-field norm");
   seen.ordinary++;
  }else if(v4){
   if(!h4||4n*m*v4%h4)throw Error("nonzero mismatch divisor");seen.nonzero++;
  }else if(h4){
   if(5n*n2*n2-(5n*h4+8n)**2n!==20n*m+16n)throw Error("fixed discriminant norm");seen.zero++;
  }else{if(a2*a2!==b2*b2)throw Error("flat factor");seen.flat++;}
 };
 for(let u=20n;u<=42n;u++)for(let w=-7n;w<=7n;w++)for(let a=0n;a<=9n;a++)for(let b=0n;b<=9n;b++){
  if((u-a)%2n||(u+w-b)%2n)continue;
  const r=[(u+a)/2n,(u-a)/2n,(-u-w+b)/2n,(-u-w-b)/2n,w-1n],V=r.reduce((p,t)=>p+t**3n,0n)+1n;
  for(let j=-6n;j<=6n;j++)if(j&&V%(3n*j)===0n)check(r,V/(3n*j));
  if(!V)check(r,80n);
 }
 check([5n,3n,-3n,-5n,-1n],100n);
 check([135n,121n,-90n,-106n,-61n],46332n);
 check([135n,121n,-90n,-106n,-61n],231660n);
 if(Object.values(seen).some(v=>v===0))throw Error("missing branch");
 return seen;
}

console.log(run()); // {"flat":116,"zero":25,"nonzero":284,"ordinary":32405}
~~~
