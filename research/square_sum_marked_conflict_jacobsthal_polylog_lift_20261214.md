# A Jacobsthal-sized positive cone gives quartic marked conflict lifts

For a fixed positive odd squarefree center C, every admissible full square-sum conflict mark at precision N has distinct positive roots, and a positive witness if desired, of size
```
O_C(N^4 [log(3N)/log log(3N)]^4).
```
For M above a suitable constant times that bound it has
```
≫_C sqrt(M) / (N² [log(3N)/log log(3N)]²)
```
vertex-disjoint conflicts with the same full marks through root cutoff M. This uses the bounded seed catalogue from [Littlewood’s N^(6+ε) lift](https://github.com/eliottcassidy2000/math/commit/ac75bdf6238cc0e4da396d6c297732b9562f8ca5) and refines the independently obtained [positive-cone N^(4+ε) bound](https://github.com/eliottcassidy2000/math/commit/a14829c61533d0ab328fe028e8e7b346938463c9). It is an upper height guarantee, not an optimal exponent.

## Find the primitive column inside the desired cone

Use a bounded integral seed S=[[y₀,u₀],[v₀,−y₀]] and an admissible residue conjugator g. The seed has v₀≠0 since y₀²+u₀v₀=2C is nonsquare. To ensure a positive witness as well, first arrange v₀<0 once per seed. A unimodular conjugation with bottom row (c,d) changes it to v₀d²+2y₀cd−u₀c², an indefinite binary form of determinant −2C. A rational direction giving a negative value can be taken primitive and completed to a unimodular matrix. Since the catalogue is fixed, this costs a bounded change of seeds and just changes g by a known residue factor.

Write (a₀,c₀) for the first column of g. Put B=L N [log(3N)/log log(3N)]² with sufficiently large absolute L. For v₀<0, take c≡c₀ mod N in [−5B/4,−B] and seek a≡a₀ mod N in [5B,6B]. If only positive port roots are needed one may also keep the v₀>0 seeds by reversing the magnitude ordering and taking c>0: use c∈[5B,6B], a∈[B,5B/4].

In either case we can ensure gcd(a,c)=1. A prime dividing both c and N does not divide a₀ by primitivity of the residue column. For all other primes ℓ dividing c, the parameter in a=a₀+Nt has one forbidden residue mod ℓ. CRT puts these residues into a common translate, so one only needs an integer avoiding the prime divisors of a fixed integer with at most ω(|c|) distinct divisors. The [quadratic Jacobsthal theorem and its Lean conclusion](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/lean/OAI/NumberTheory/Jacobsthal/Conclusions/QuadraticBound.lean) guarantee such a t within O(ω(|c|)²) consecutive choices. Since ω(|c|)=O(log(3N)/log log(3N)), the intervals have enough room. This is the same primitive-column issue as in general [small lifts of SL₂](https://ems.press/journals/jems/articles/14299722), with an additional sign and ratio restriction. The elementary inclusion–exclusion method of Littlewood instead gives the N^(4+ε) form with B chosen slightly larger.

Complete (a,c) to G₀ in SL₂(Z) with entries O(B) via bounded Bézout coefficients. Since G₀⁻¹g fixes the first basis vector mod N and has determinant 1, it is U(k₀)=[[1,k₀],[0,1]] modulo N for a unique k₀. All G=G₀U(k) with k≡k₀ mod N are valid lifts.

## The congruence shear supplies the positivity for free

The k² coefficient in U(k) S U(k)⁻¹ is −v₀E₁₂. Conjugating by G₀ gives −v₀[[-ac,a²],[-c²,ac]]. Thus the leading coefficients in the two root coordinates x=(T₁₂+T₂₁)/2, y=T₁₁ are −v₀(a²−c²)/2 and v₀ac; the z coefficient is −v₀(a²+c²)/2. Our cone gives positive root coefficients comparable to B², and gives positive z when v₀<0. The leading ratio x/y is (s−1/s)/2 with s=max(|a|,|c|)/min(|a|,|c|)≥4, so it is at least 15/8. Lower coefficients are O_C(B²). Therefore sufficiently large k (with threshold depending only on C) gives positive unequal roots, both strictly increasing. Choosing such a k=O_C(N) in its residue gives size O_C(B²N²), without a second parabolic move on the left.

For M sufficiently large compared with B²N², take k in [T,1.1T], where T is a suitably small constant times sqrt(M)/B. There are ≫T/N allowed values. The leading ratio ≥15/8 makes the two root ranges disjoint across this short interval, and strict increase on each side rules out any repeated endpoint. This proves the matching bound while retaining the witness mark.

## Archive and exact check

- [March oriented simplex face marks](https://github.com/eliottcassidy2000/math/blob/ca1a695b90b51775a6398296c33a17b3938d1710/05-knowledge/results/polygon_tournament_s201.out): keep the exact coordinates a mark constrains, rather than applying an unmarked repair afterward.
- [June resonance lattice](https://github.com/eliottcassidy2000/math/blob/8bda201785269d29c5aee56b98d844146a0cde35/07-reflections/resonance-lattices-everywhere-s605.md): the same determinant constraint becomes constructive when the order of elimination changes.
- [October Berggren cone orientation](https://github.com/eliottcassidy2000/math/blob/25a3e6975bc31ed25df363271aaeec8e945bd582/05-knowledge/results/berggren_ap_square_nonregular_20261019.md): a sign is part of the cone state, not something deducible from the unmarked arithmetic carrier.

The following local smoke test verifies 416 parity-compatible modular column and seed cases, including both signs for the port-only positivity check. It checks integral mark preservation and the norm equation, not the asymptotic Jacobsthal theorem.
```js
const mod=(a,n)=>(a%n+n)%n;
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return Math.abs(a);};
function eg(a,b){if(!b)return [a,1,0];const[g,x,y]=eg(b,a%b);return[g,y,x-Math.floor(a/b)*y];}
const mul=(a,b)=>[a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]];
const inv=a=>[a[3],-a[1],-a[2],a[0]];
let count=0;
for(let n=2;n<=14;n+=2)for(let ra=0;ra<n;ra++)for(let rc=0;rc<n;rc++)if(gcd(gcd(ra,rc),n)===1){
 let rb=-1,rd=-1;for(let b=0;b<n&&rb<0;b++)for(let d=0;d<n;d++)if(mod(ra*d-rc*b,n)===1){rb=b;rd=d;break;}
 for(const sign of [-1,1]){
  const gbar=[ra,rb,rc,rd].map(BigInt),S=[1n,45n*BigInt(sign),BigInt(sign),-1n],B=mul(mul(gbar,S),inv(gbar));
  if((B[1]-B[2])%2n!==0n)continue;
  const Z=4*n*n, c0=sign>0?5*Z:-Z,c=c0+mod(rc-c0,n),a0=sign>0?Z:5*Z;
  let a=a0+mod(ra-a0,n);while(gcd(a,c)!==1)a+=n;
  if(a>a0+Z/4)throw Error("cone search");
  const [g,s,t0]=eg(a,Math.abs(c)),t=c>0?t0:-t0;
  if(g!==1)throw Error("primitive");
  const k=20*n+mod(s*rb+t*rd,n),G=[a,a*k-t,c,c*k+s].map(BigInt);
  const A=mul(mul(G,S),inv(G));
  if(A.some((v,i)=>(v-B[i])%BigInt(n)!==0n))throw Error("mark");
  const x=(A[1]+A[2])/2n,y=A[0],z=(A[1]-A[2])/2n;
  if(x<=y||y<=0n||x*x+y*y-z*z!==46n)throw Error("conflict");
  count++;
 }
}
if(count<400)throw Error("coverage");
return count;
```

## Optional extra iterated-log saving

The [strengthened Jacobsthal conclusion](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Jacobsthal/Conclusions/IteratedLogBound.lean), with the interval quantifiers and bound defined in its [model](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Jacobsthal/Conclusions/IteratedLogModel.lean), divides the available interval length bound by (log log(3k))² when k is the number of bad primes. Since k²/(log log(3k))² is eventually increasing and here k≪log N/log log N, the same construction permits replacing every log N/log log N scale in the displayed guarantees by
```
log N / (log log N · log log log N)
```
for sufficiently large N. The nominal exponent 4 is unchanged. The Lean dependency was read; these square-sum deductions were not formalized in Lean.
