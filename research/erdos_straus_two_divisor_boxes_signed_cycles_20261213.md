# Erdős–Straus as a negative cycle in one of two divisor-box quotients

**PROVED as an exact geometric reformulation and a growth criterion, not a resolution.** For a prime p≡1 mod 4, the two p-divisibility types of [Erdős #242](https://www.erdosproblems.com/242) become the same signed-graph test on two different divisor boxes, with the **same** possible moduli. The obstruction is a balanced signed quotient for every box, not mere failure of subgroup generation.

## 1. The two boxes

For any m≥3 odd and gcd(N,m)=1, the equation m/N=1/u+1/v is equivalent to
```
(mu−N)(mv−N)=N²,   mu−N>0, mv−N>0.
```
The two factors are positive because either unit fraction is strictly smaller than the sum. Thus it suffices to find a positive d|N² with d≡−N mod m; its partner e=N²/d has the same congruence because N is a unit. Equivalently, two divisors U,V of N satisfy U≡−V mod m: take d=NU/V and e=NV/U. Conversely a divisor d|N² gives U=d/g and V=N/g, both divisors of N, for g=gcd(d,N).

For primes p≡1 mod 4 use m=3 mod 4, m>0, and the following charts:

| p-divisibility pattern | N | Returned denominators |
|---|---|---|
| Exactly two multiples of p | (p+m)/4, with p∤N | N, pu, pv |
| Exactly one multiple of p | (pm+1)/4 | pN, u, v |

For the first row, remove 1/N and multiply the remainder by p. For the second, a solution with p-multiple denominator pN and the other two denominators prime to p requires p|(4N−1) by reducing 4/p−1/(pN). Setting 4N−1=pm gives the second row. In that row gcd(N,m)=1 automatically. Conversely any solutions of its box cannot have only one of u,v divisible by p (their sum has denominator prime to p), nor both (then multiplying the three-term identity by p would give 4 as a sum of three positive unit fractions, at most 3). There are no patterns with zero p-multiples, by reducing denominators modulo p, or with three, by the same bound. Also u≠v: equality would require m|2N, impossible. The two returned p-multiples in the first row are distinct from N; likewise the sole p-multiple of the second row. Thus these box certificates recover **distinct** positive denominators for the hard prime class. The prime reduction and these two arithmetic types are classical; compare the parameterization in [Bloom and Elsholtz, Theorem 1](https://www.math.tugraz.at/~elsholtz/WWW/papers/bloom-elsholtz-naw5-2022-23-4-237.pdf#page=4).

## 2. Geometric certificate: frustration in a signed residue quotient

Write N=∏ℓ_j^e_j. Form the grid box with vertices (a_j), 0≤a_j≤e_j, and one unit edge per allowable increment. At each vertex read the residue of its divisor ∏ℓ_j^a_j in G=(Z/mZ)^×. Project to G/{±1}; choose one representative of each opposite pair. Mark each projected edge with + if its two original vertices use the same sign relative to their respective representatives, and − if their signs differ. Keep parallel edges and loops; their signs are genuine data.

Then these conditions are equivalent:
1. The box produces a two-unit decomposition.
2. Some quotient vertex has divisors on both sheets.
3. The signed multigraph has a closed walk of negative sign, equivalently it admits no consistent ± label on its vertices.

If two divisors share an opposite pair on different sheets, project grid paths from 1 to both and reverse one to get a negative walk. Conversely, if every quotient vertex has only one sheet, the actual signs of its divisors define a consistent labeling; every walk then has positive sign. A negative walk need not lift as an arbitrary walk at fixed exponents: it certifies the *existence of two actual divisors*, whose lifts are already represented in the graph. This is why the finite box cannot be replaced by an unrestricted Cayley graph. For example m=7,N=9 (p=29 in the two-multiple chart) has divisor residues {1,3,2}. It has no negative cycle, even though 3 alone generates the full group, including −1. The exponent budget really matters.

This is an exact transfer of the repo's [signed half-gain cycle test](https://github.com/eliottcassidy2000/math/commit/b0783ed20a9a721d8d044539c672dbf21a17de3d) at the level of parity consistency, not a transfer of its book-cover hypotheses. In this graph all edges come from legal divisor increments; the sign records exactly what ordinary quotient connectivity forgets.

## 3. A stabilizer cut from product-set growth

Let D be the residues of all divisors and H its multiplicative stabilizer. Failure means D∩(−D)=∅, so −1∉H and |D/H|≤[G:H]/2. In G/H the set D/H is aperiodic. It is the product of the projected progressions {1,ℓ_j,…,ℓ_j^e_j}. Each prefix product is aperiodic as well, since any stabilizer of a prefix preserves the final product. Iterating [Kneser's addition theorem](https://arxiv.org/abs/1303.3539), in multiplicative notation, proves the necessary cut on a failed box:
```
1 + Σ_j min(e_j, ord_(G/H)(ℓ_j H)−1) ≤ [G:H]/2,
for H=Stab(D) and −1∉H.
```
Finding that **every** subgroup H avoiding −1 violates this inequality is therefore sufficient. It is not necessary: the graph can certify an antipodal collision before the size threshold.

For example if m=2r+1 is prime with r prime odd, and at least one factor ℓ_j is a quadratic nonresidue modulo m, a failed box must have H=1. The only nontrivial subgroup of odd order is the quadratic-residue subgroup; if it stabilized D, the presence of 1 and a nonresidue would force all of G. Thus in this case a sufficient explicit budget is
```
Σ_j min(e_j, ord_m(ℓ_j)−1) ≥ r.
```
For m=3 the two sheets are just {1,−1}: the exact criterion is that N have a prime divisor congruent to −1 modulo 3.

## 4. A two-edge certificate inside a hard residue class

Take m=11 and make the two-multiple N divisible by 13·31=403. The parallel edges from the classes of 1 to 2, using 13 and 31, have opposite signs since 13≡2 and 31≡−2 mod 11. Hence any p with p≡−11 mod 1612 and gcd(p,N)=1 is handled by this chart. Intersecting with p≡1 mod 840 gives p≡178921 mod 338520, including the prime 178921. Its distinct denominators from this pair of divisors are
```
44733, 1032732012, 2462668644.
```
This is a graph certificate inside a standard difficult residue class, not a new catalogue claim about this progression's soluble status. The unresolved step is still to force an unbalanced quotient in **at least one** box for each p; neither the sign criterion nor its growth bound does that.

## Exact replay

This independently compares the divisor-square criterion, explicit opposite pairs, and signed-graph balance in 3,949 coprime boxes. The program uses only small exact integers for the comparisons. The illustrative Egyptian fraction identity is verified by cross multiplication with BigInt.

```js
function gcd(u,v){return v?gcd(v,u%v):u}
function prime(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;}
function divs(n){const L=[];for(let d=1;d*d<=n;d++)if(n%d===0){L.push(d);if(d*d<n)L.push(n/d)}return L;}
function graph(n,m){
 const D=divs(n), R=new Map();
 const base=x=>Math.min(x,m-x),sgn=x=>x>m-x?1:0;
 const A=new Map();
 const edge=(x,y,t)=>{
  if(!A.has(x))A.set(x,[]);if(!A.has(y))A.set(y,[]);
  A.get(x).push([y,t]);A.get(y).push([x,t]);
 };
 const neg=new Map();let witness=null;
 for(const u of D){
  const r=u%m;if(R.has(m-r))witness=[u,R.get(m-r)];
  R.set(r,u);
  let k=n/u;
  for(let p=2;p*p<=k;p++)if(k%p===0){let s=u*p%m;edge(base(r),base(s),sgn(r)^sgn(s));while(k%p===0)k/=p;}
  if(k>1){let s=u*k%m;edge(base(r),base(s),sgn(r)^sgn(s));}
 }
 let unbalanced=false;
 for(const v of A.keys())if(!neg.has(v)){
  const q=[v];neg.set(v,0);
  for(const x of q)for(const [y,t] of A.get(x)){
   let w=neg.get(x)^t;
   if(!neg.has(y)){neg.set(y,w);q.push(y);}else if(neg.get(y)!==w)unbalanced=true;
  }
 }
 const direct=divs(n*n).some(d=>(d+n)%m===0);
 if(Boolean(witness)!==direct||unbalanced!==direct)throw Error(JSON.stringify({n,m,witness,unbalanced,direct}));
 return witness;
}
let count=0;
for(let n=1;n<=225;n++)for(let m=3;m<=45;m+=2)if(gcd(n,m)===1){graph(n,m);count++;}
let a=0;while(a%840!==1||(a+11)%1612)a++;
const period=840*403;let p=a;while(!prime(p))p+=period;
const t=(p+11)/4,U=13,V=31,d=t*U/V,e=t*V/U;
const I=[t,p*(t+d)/11,p*(t+e)/11];

const [x,y,z]=I.map(BigInt),P=BigInt(p);
if(count!==3949||p!==178921||!graph(t,11)||graph(9,7)||
  4n*x*y*z!==P*(x*y+x*z+y*z)||new Set(I).size!==3)throw Error("replay");
console.log({count,p,I});
```
