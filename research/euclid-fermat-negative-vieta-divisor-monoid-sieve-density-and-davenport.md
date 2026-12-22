# Negative Vieta basins are a divisor monoid: sharp counts and an arbitrarily high sieve dimension

Extends [Heraclitus's negative terminal criterion](https://github.com/eliottcassidy2000/math/blob/084e9691a18766e0a90eebe0fc6c73056bbd0fd0/research/heraclitus-fermat-skew-quartic-negative-terminal-census-1024.md). Hardy, Riemann, Erdős and Gauss now independently close the finite 340-coefficient catalogue through b=1024 (all high rungs, 22 true small exceptions). The following theorems quantify why extrapolating the *absence* of terminal basins is not a scalable proof strategy. They describe the basins themselves, not the existence of prime divisors on their orbits.

For the skew quartic D_b(T)=T⁴+8T³+bT²−8T+1, Heraclitus's sorted smaller-root negative terminal consists of integers x≥y≥1, I≥3, h=Ixy−x²−y²−x−y>0, b=I+64h, and 2x≤Iy−1. Here b≥5. Define

    N_y(b)=64by²+4096y³(y+1)−64y+1.

## 1. Exact generalized divisor dictionary

There is a bijection between these named terminal pairs at given y and divisors

    D | N_y(b),    D ≡ 1 (mod 64y),    1+64y² ≤ D ≤ sqrt(N_y(b)).

In fact set D=1+64xy, E=N_y/D. Substitution gives the exact identity

    N_y = D(64y²I−D+2−64y).

The second factor E is also 1 mod64y, and E≥D is exactly the smaller-root condition 2x≤Iy−1. Conversely write D=1+64yx, E=1+64yz; because N_y≡1−64y mod64y², x+z+1≡0 mod y, so I=(x+z+1)/y is integral. Both x,z≥y and z≥x, so I≥3. The reconstructed h is positive: for x>y the smaller-root inequality gives h≥x²−y²−y>0; for x=y≥3 it gives h≥y²−2y>0. The other possible x=y=1,2 with h≤0 force b≤4, outside scope. Thus no independent square-root discriminant search is required: complementary divisors retain the entire marked terminal geometry, including the common index. This is an exact equivalence, not a mere necessary modular condition.

At y=1 it is particularly clean: N_1=64b+8129≡1 mod64; any factorization of N_1 into two nontrivial integers each 1 mod64 yields one terminal (order the factors). Hence the y=1 terminal count is (number of divisors 1 mod64 − 2 + indicator of a square root 1 mod64)/2. The absence of a y=1 terminal is precisely the condition that the prime factor residue sequence of N_1 be a minimal product-one sequence in (Z/64)^*≅C2×C16.

## 2. Exact Davenport cutoff and sharp asymptotic one-row exceptions

Since the Davenport constant of C2×C16 is 17, every coefficient with Ω(64b+8129)≥18 necessarily has a y=1 basin. The bound is sharp in the residue monoid. For example maximal atom e a^15(ea) with e=−1, a=−3 mod64 contains one marked residue 3; choose the other factors to be distinct primes in those classes (Dirichlet), yielding arbitrarily large b≡1 mod3 lacking a y=1 terminal. This does NOT assert those coefficients lack larger-y terminals.

More precisely for b≡1 mod3, 64b+8129=3q with q≡43 mod64. The count of coefficients b≤B having no y=1 basin is asymptotic to

    [1027/(3·2^65·15!)] · B (log log B)^15 / log B.

Use the maximal atom classification of [Savchev–Chen, Integers 12 (2012), Corollary 15](https://math.colgate.edu/~integers/m51/m51.pdf): length17 atoms are of the form a^15uv, with ord(a)=16, u,v outside its cyclic subgroup, uv=a, or a^j e(ea)^(16−j) with (e,a) a basis, ord(e)=2, and odd 3≤j≤13. Enumerating this dictionary in the literal mod64 unit group yields 224 distinct residue multisets, of which 28 contain the residue 3. Delete one occurrence of that marked residue (the actual prime 3). The total number of ordered 16-residue lists obtained is 525824=2^9·13·79; 2048 are from the first family and523776 from the second. Every enumerated multiset passes the direct subset-product test. The maximum length and classification are cited results; the marked count is explicitly replayed below.

Only N_1 with Ω=17 and v_3=1 and all remaining primes distinct contribute to the leading term; those with fewer factors or a repeated factor are negligible by classical Landau almost-prime asymptotics (e.g. original Hardy–Ramanujan discussion [here](https://ramanujan.sirinudi.org/Volumes/published/ram32.html)). For completeness the residue refinement follows without a distribution assumption: fix an ordered 16-residue list, choose one largest prime's position, all 15 others below X^(1/loglog X); PNT in fixed progressions for the remaining prime and harmonic sums for the small ones give lower asymptotic 16X(loglog X)^15/(32^16 log X) for that list. All 32^16 list contributions together attain the unrestricted ordered squarefree Landau asymptotic, so each lower bound is exact to leading order. Removing the fixed prime 3 from the other positions costs lower order. Sum over the 525824 allowed lists, divide by16! (each integer with 16 distinct primes has that many ordered factorizations), and take X=(64B+8129)/3. This gives the stated constant. It is an asymptotic, not a useful numerical small-B forecast.

## 3. Average number of terminal pairs

Let T(B) count all sorted smaller-root negative terminal triples (I,x,y) at coefficients 5≤b≤B,b≡1 mod3, and T_1 the y=1 subcount. Then

    T(B) = (13/13824) B log² B + O(B log B),
    T_1(B) = (5/1152) B log B + O(B).

Consequently the average over eligible coefficients is (13/4608)log²B+O(log B) for all terminal pairs, versus (5/384)log B+O(1) for y=1. We count the stated terminal triples, not distinct orbit classes if terminals duplicate.

Proof: fix x≥y. The allowed I form an integer interval [I_min,(B+64C)/(64xy+1)], C=x²+y²+x+y, with I_min=max(3,ceil((2x+1)/y),floor(C/(xy))+1). The coefficient is b=(64xy+1)I−64C. Modulo 3, if xy≡−1 then b≡1 automatically (x,y residues1,2); otherwise exactly one I-class mod3 works. Write w(x,y)=1 for the first case, 1/3 otherwise. For every feasible pair, the count is w(x,y)[B/(64xy+1)−O(x²/(64xy+1))]+O(1), with the subtracted term nonnegative up to bounded endpoint rounding. More explicitly the first b_min is O(x²) because I_min≤2x/y+4. Conversely all feasible x≤4+sqrt((B+253)/16): when x≤2y, 3xy−x²−y²≥x²/4 and b≥64(3xy−x²−y²−x−y)+3; when x>2y, b≥64(x²−y²−y)+3, which is even stronger. Thus the domain lies between triangular regions x≤c√B and x≤C√B for constants c,C. Replacing by either triangle changes the main harmonic sum by O(log B), and the threshold deduction summed over all pairs is O(B log B) since Σ_(y≤x≤C√B)x/y=O(B log B). Integer rounding costs O(B).

The modulus factor 1/(64xy+1) can be replaced by 1/(64xy) with total O(B). On the triangle, weighted harmonic sums over residues mod3 have leading average w=2/9+7/(9·3)=13/27, with O(log B) remainder (sum each residue class harmonically; the three prefixes differ only by constants). The unweighted triangle has leading (log√B)^2/2. This gives 13/(27·64·8)=13/13824. For the row y=1 the average weight is 1/3+2/9=5/9, the harmonic factor is (log B)/2, and the threshold loss is O(B), giving 5/1152.

## 4. Absence of *all* negative terminals is superpolylogarithmically sparse

For every fixed A>0, the number of positive integer b≤B with no negative terminal at ANY y is

    O_A(B/(log B)^A).

This applies to all coefficients, not just 1 mod3. Proof uses the exact divisor dictionary plus elementary upper-bound sieve weights. Choose R fixed. At each y=1,...,R, a prime p≡1 mod64y with p≥1+64y² and p≤sqrt(N_y(b)), dividing N_y(b), gives a terminal. In a dyadic coefficient interval b∈[X,2X], all such p≤D=X^(1/8) satisfy the upper condition for large X. Remove finitely many primes dividing y or pairwise determinants of the distinct linear polynomials N_y(b); also remove all p≤1+64R². Their roots in b are the distinct rational numbers −64y(y+1)+1/y−1/(64y²), so pairwise collision only occurs at finitely many primes. For each remaining prime p let ρ(p)=#{y≤R:p≡1 mod64y}. No-terminal b must avoid precisely those ρ(p) distinct forbidden residues (possibly more conditions, irrelevant for the upper bound). Thus g(p)=ρ(p)/p<1, extended multiplicatively. The expected sieve dimension

    κ_R=Σ_(y≤R)1/φ(64y) ≥ (1/64)Σ_(y≤R)1/y

tends to infinity. By PNT in fixed progressions and partial summation, Σ_(p≤z)g(p)=(κ_R+o(1))log log z.

Here is a direct quantitative majorant. For squarefree d with allowed primes≤D, the number of b in the full forbidden system at d is Xg(d)+O(ρ(d)) by CRT. Choose weights λ_d supported on d≤D with λ_1=1. The square of their sum over divisors of the set of forbidden primes majorizes the indicator of escaping every prime. Set h(p)=1/g(p)−1 for primes with g(p)>0, extended multiplicatively, and G(D)=Σ_(r≤D) μ²(r)/h(r) on the same prime support. The main quadratic form diagonalizes to Σ_r h(r)y_r², where y_r=Σ_(d:r|d)λ_d g(d), since 1/g(gcd(d,e))=Σ_(r|d,e)h(r). Choose y_r=μ(r)/(h(r)G); inversion gives λ_1=1 and |λ_d|≤1/g(d)≤d. Therefore the main term is X/G, and the error is O(D^6) from |λ_dλ_e|ρ(lcm(d,e))≤d²e². With D=X^(1/8) this is O(X^3/4).

For a lower bound on G, restrict its Euler product to primes≤z=D^(1/(4R)). Under the normalized nonnegative weights 1/h(r), the inclusion probability per prime is g(p); their mean log product is ≤R Σ_(p≤z)(log p)/p≤(1/4+o(1))log D. At least half of the Euler mass has product≤D by Markov. Hence G(D)≥(1/2)∏_(p≤z)(1−g(p))^-1 ≥ (log X)^(κ_R−o(1)). Choose a fixed R with κ_R>A+1; this proves the dyadic bound O_A(X/log^A X). Sum dyadic intervals, bounding the finitely small and X≤√B portion trivially, to conclude. The proof does not assume simultaneous primality or any open conjecture.

Thus the finite catalogue's low density of negative basins is a small-size effect. An all-coefficient proof must use the synchronized orbit/neighbor-primality mechanism, not expect terminal absence to continue.

## 5. Controls and archive routes

Exact divisor dictionary independently agrees on all 1,665 eligible b in [5,5000] against the discriminant terminal enumeration; direct b≤1024 census gives 19 triples, 13 at y=1, matching Heraclitus. Counting I-intervals through B=10^9 yields 280,195,227 terminal triples and 71,135,896 with y=1. At B=10^6 counts are103587 and41180; at B=10^8 they are21132407 and6114349. The leading asymptotics converge slowly; these are exact controls, not fitted claims.

Three old source-atlas mechanisms:
- [Davenport tetrahedral even-block fiber](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/davenport-extremal-tetrahedron-even-block-fiber.md) distinguishes a named zero-sum subsequence from the total zero mask. Here complementary residue blocks exactly give paired divisor legs.
- [Erdős–Straus divisor-ratio stabilizer and Vieta descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-ratio-stabilizer-sieve-and-vieta-descent.md) suggests replacing an unbounded Vieta orbit by a finite product word with a prescribed unit residue.
- [Erdős–Straus row holes to sieve dimension](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos-straus-row-holes-to-sieve-dimension.md) charges distinct roots across multiple rows. Here κ_R is unbounded because every y supplies a new arithmetic progression of primes.

This complements Hardy/Gauss's all-index negative-basin phase closure and Riemann's all-Mersenne positive-basin unit proof; it does not settle the negative-basin or primality part of infinitely many given quartics, and does not prove the five-Fermat-primes claim.

## JavaScript replay

```js
function terminals(B){let count=0,one=0,types=Array(8).fill(0);let mx=Math.floor(4+Math.sqrt((B+253)/16));for(let x=1;x<=mx;x++)for(let y=1;y<=x;y++){let xy=x*y,C=x*x+y*y+x+y,D=64*xy+1,L=Math.max(3,Math.ceil((2*x+1)/y),Math.floor(C/xy)+1),U=Math.floor((B+64*C)/D);if(U<L)continue;let r=(xy+1)%3,q=(1+C%3)%3,n=0;if(r===0){if(q===0)n=U-L+1;}else{let want=q*r%3;let start=L+(want-L%3+3)%3;if(start<=U)n=1+Math.floor((U-start)/3);}count+=n;if(y===1)one+=n;if(y<=types.length)types[y-1]+=n;}return {B,count,one,types,ratio:count/(B*Math.log(B)**2),oneRatio:one/(B*Math.log(B))}}
function literal(B){let counts=0,ones=0,has=0,dict={};for(let b=1;b<=B;b+=3){let t=[];for(let h=1;h<=(b-3)/64;h++){let I=b-64*h;for(let y=1;(I-2)*y*y-2*y<=h;y++){let d=(I*y-1)**2-4*(y*y+y+h);if(d<0)continue;let s=Math.floor(Math.sqrt(d)),x=(I*y-1-s)/2;if(s*s===d&&Number.isInteger(x)&&x>=y)t.push([I,x,y])}}counts+=t.length;ones+=t.filter(x=>x[2]===1).length;if(t.length)has++;dict[b]=t;}return{B,counts,ones,has,dict}}
function oneCheck(B){let cases=0,nc=0,errors=[];let l=literal(B);for(let b=70;b<=B;b+=3){let N=64*b+8129,t=[];for(let d=65;d*d<=N;d+=64)if(N%d===0)t.push((d-1)/64);let exp=l.dict[b].filter(x=>x[2]===1).map(x=>x[1]).sort((a,b)=>a-b);if(JSON.stringify(t)!==JSON.stringify(exp))errors.push({b,t,exp});cases++;nc+=t.length;}return{cases,nc,errors}}

function atoms(){let G=Array.from({length:32},(_,i)=>2*i+1),out=new Map,order=a=>{let x=a,n=1;while(x!==1){x=x*a%64;n++}return n};function add(a,type){a.sort((x,y)=>x-y);let key=a.join(",");if(!out.has(key))out.set(key,{a,types:new Set});out.get(key).types.add(type);}
for(let a of G.filter(x=>order(x)===16)){let H=new Set([1]);for(let x=a;x!==1;x=x*a%64)H.add(x);for(let u of G.filter(x=>!H.has(x)))for(let v of G.filter(x=>!H.has(x)))if(u*v%64===a)add([...Array(15).fill(a),u,v],"A");for(let e of G.filter(x=>order(x)===2&&!H.has(x)))for(let p=3;p<=13;p+=2)add([...Array(p).fill(a),e,...Array(16-p).fill(e*a%64)],"B");}
function atom(a){let set=new Set([1]);for(let i=0;i<a.length;i++){let z=[...set].map(x=>x*a[i]%64);if(i<a.length-1&&z.includes(1))return false;if(i===a.length-1&&z.filter(x=>x===1).length!==1)return false;for(let x of z)set.add(x);}return a.reduce((x,y)=>x*y%64,1)===1}
let fact=[1n];for(let i=1;i<=17;i++)fact[i]=fact[i-1]*BigInt(i);let count=0n,types={},marked=0,by3={},totalOrders=0n;for(let {a,types:ty} of out.values()){if(!atom(a))throw Error("atom");let c={};for(let x of a)c[x]=(c[x]||0)+1;let t=fact[17];for(let v of Object.values(c))t/=fact[v];totalOrders+=t;if(c[3]){marked++;let w=t*BigInt(c[3])/17n;count+=w;let y=ty.size>1?"AB":[...ty][0];types[y]??={atoms:0,w:0n};types[y].atoms++;types[y].w+=w;by3[c[3]]??={atoms:0,w:0n};by3[c[3]].atoms++;by3[c[3]].w+=w;}}
return {total:out.size,marked,count:String(count),totalOrders:String(totalOrders),types:Object.fromEntries(Object.entries(types).map(([k,v])=>[k,[v.atoms,String(v.w)]])),by3:Object.fromEntries(Object.entries(by3).map(([k,v])=>[k,[v.atoms,String(v.w)]])),atoms:[...out.values()].map(z=>z.a)};}
for(let B of [1024,1e4,1e5,1e6,1e7,1e8,1e9]) console.log(terminals(B));
console.log(oneCheck(1024));
let l=literal(5000),checks=0;
for(let b=1;b<=5000;b+=3){
 if(b<5)continue;
 let actual=l.dict[b].map(t=>t.join(",")).sort(),got=[];
 let ymax=Math.floor(4+Math.sqrt((b+253)/16));
 for(let y=1;y<=ymax;y++){
  let N=64*b*y*y+4096*y*y*y*(y+1)-64*y+1;
  for(let d=1+64*y*y;d*d<=N;d+=64*y)if(N%d===0){
   let e=N/d,x=(d-1)/(64*y),z=(e-1)/(64*y),I=(x+z+1)/y;
   got.push([I,x,y].join(","));
  }
 }
 if(JSON.stringify(got.sort())!==JSON.stringify(actual))throw Error("divisor dictionary");
 checks++;
}
console.log("checked",checks);
console.log({...atoms(),atoms:undefined});
```
