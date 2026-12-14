# The exact finite coefficient-prime bank for bounded tame Tate thickness

In the [unmarked symplectic tame comparison](https://github.com/eliottcassidy2000/math/commit/3e370b8beaefa74bcb2357021bb54444c4575f36), prime-to-p Tate torsion retains the Weil pairing with fixed target, but the points of the cyclotomic line are not labeled. Work over a finite unramified extension of Q_p with residue size Q; write the split Tate parameter as p^m ωu and assume an **external** integer height bound 1≤m≤H. Principal units u are invisible in this tame problem. The target is exactly the all-level tame class, not the integer thickness: [the residue-field extension](https://github.com/eliottcassidy2000/math/commit/df70bd890130d166b40c7e4626f98c2c06ba4739) identifies (m,ω) with (p^(2k)m,ω^(p^(2k))) where defined.

**Result.** Let S consist of all primes ℓ≤√H except p, together with every prime divisor of Q−1. Every fixed coefficient-prime bank that distinguishes all tame classes on this box must include S. For all sufficiently large H, S alone suffices, with one explicit finite level per prime. The largeness threshold can be taken absolute, independent of p and Q. For every H≥4, including small H, S plus at most 1+ceil(log₂(1+R)) level-one auxiliary primes suffices, where R is the count of primes in (√H,H] other than p. This bounds the **number** of coefficient primes, not their sizes in the elementary auxiliary construction.

## Mandatory primes and finite precision

For a prime r≤√H other than p, compare m=1 and m'=r², both unit parts trivial. At every coefficient prime except r, scaling by the unit r is an isomorphism on all levels. At r, inertia detects the valuation discrepancy. Similarly if ℓ divides Q−1 and is unqueried, two parameters with m=1 and different ℓ-primary Teichmüller parts but identical other parts are invisible to every queried prime. The probes are fixed coefficient-prime modules, not a new probe of a product level that secretly queries additional primes.

At ℓ∈S, use one level of depth j_ℓ=floor(log_ℓ H)+max(3,v_ℓ(Q−1)). The Tate cocycle comparison for a symplectic line rescaling a says m'≡a²m and ω'≡ω^(a²) in the matching Kummer coordinates. The depth is beyond both thickness valuations and retains the normalized square test (mod ℓ for odd ℓ, mod 8 for ℓ=2). It also retains the full ℓ-primary unit coordinate, with a² prescribed modulo its exponent as soon as the thickness ratio is known. The same a ties both coordinates together.

## Why the mandatory bank eventually suffices

Suppose the bank collides on two inputs. The squarefree representative d of m'/m equals that of mm', with d≤H². If d>1, the primitive quadratic character of Q(√d) has conductor Δ≤4H². By [Pollack, Bounds for the first several prime character nonresidues, Theorem 1.1](https://www.pollack-math.net/hudson.pdf), for sufficiently large Δ there are more than two odd nonresidue primes up to Δ^(1/(4√e)+ε) (discarding 2 if needed), for any fixed small ε>0. Choose ε so the displayed bound is o(√H), uniformly using Δ≤4H². Remove p and still retain an odd coefficient prime ℓ≤√H with character −1. For the finitely many smaller Δ one can preselect distinct odd nonresidue primes, so the same conclusion holds above one absolute H threshold. At that ℓ, either the thickness valuations differ or, after cancelling their common ℓ-power, their ratio is a nonsquare mod ℓ. Both contradict the finite comparison. Thus d=1.

All valuations away from p for primes ≤√H are already fixed. A prime larger than √H occurs with exponent at most one in either thickness. A square ratio therefore cannot change its valuation either. It follows that m'/m=p^(2k). On each ℓ-primary Teichmüller component the finite comparison now forces ω'=ω^(p^(2k)), using the chosen depth to cancel m and read the exponent. That is precisely the all-level ambiguity; no extra comparisons are required. Hence S is exact for sufficiently large H.

## Elementary finite completion and an exact bit bound within a baseline bucket

After the mandatory valuations, factor any candidate thickness as A p^t r, where A is known from the small-prime valuations and r is 1 or a single large prime other than p. Modulo all-level thickness ambiguity, its remaining label is (r,t mod 2). In the current baseline bucket two candidates with that label already have equivalent Teichmüller parts by the depth argument. A prime ℓ>max(H,Q) contributes one bit, the quadratic character on m, at depth one; it sees no residue-unit factor. Its sign on A is common and known.

By quadratic reciprocity and CRT, and then Dirichlet's theorem to choose actual primes in the resulting class, one can assign arbitrary signs at p and at the finitely many large candidate primes. For 2, select the appropriate class mod 8 within 1 mod 4; for odd primes select a square or nonsquare residue. This gives a global code for r, plus one parity bit for t. Relative to a *fixed mandatory baseline bucket* with B compatible all-level classes, precisely ceil(log₂ B) further large-prime observations suffice and are necessary if probes are restricted to primes ℓ>max(H,Q). To see sufficiency, choose a nonzero parity codeword when B>1 and allocate the two parity variants of each r to a distinct pair of words differing by this codeword. Single labels use the remaining words; if r=1 occurs reserve its mandated word(s) (zero for the even case and the parity codeword for the odd case). Each code coordinate is realized by a separate large prime as above. Necessity is the binary branching bound. This adaptive completion is not a claim that the elementary global coding uses consecutive small primes.

## The eñe/ghost boundary

In [Pérez-Marco's eñe paper, Lemma 16 and Corollary 17](https://arxiv.org/html/2606.01395v2), the product multiplies Newton sums after logarithmic differentiation. For each Galois word g on a Tate module, the characteristic polynomial det(1−Tρ(g)) equals (1−T)(1−χ(g)T) in the triangular Tate basis regardless of the extension class. All power ghosts, and all eñe products made only from these return polynomials, therefore agree even when the bank above distinguishes the inputs. The finite bank keeps Kummer square data from the extension instead. This explains the information boundary in the proposed transport, not a global height estimate or an absolute-shtuka construction. The [vibemath collection](https://github.com/dannyadkins/vibemath) supplied the proof-plus-replay format; this note does not claim a Lean formalization.

## Finite replay

The program selects actual auxiliary primes with the requested signatures on four small boxes (trivial residue units), and checks all 2,703 pairs against the all-level thickness equivalence. It does not test the analytic prime bound or bound how far the elementary CRT search can run in larger boxes.

```js
function prime(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;}
function pow(a,e,p){let t=1;while(e){if(e%2)t=t*a%p;a=a*a%p;e=Math.floor(e/2);}return t;}
function leg(a,l){return pow(a%l,(l-1)/2,l)===1?1:-1;}
function fac(n,p){let v=0;while(n%p===0){n/=p;v++;}return [v,n];}
function base(m,S){
 return S.map(l=>{const [v,u]=fac(m,l);return v+":"+(l===2?u%8:leg(u,l));}).join("|");
}
function cls(m,p){const [v,u]=fac(m,p);return u+":"+(v%2);}
let comparisons=0;
for(const [p,H] of [[2,24],[3,30],[5,42],[11,45]]){
 const P=Array.from({length:H},(_,i)=>i+1).filter(prime);
 const S=P.filter(l=>l!==p&&(l*l<=H||(p-1)%l===0));
 const R=P.filter(l=>l!==p&&l*l>H);
 const masks=Math.ceil(Math.log2(R.length+1)), L=[];
 for(let k=0;k<=masks;k++){
  for(let l=H+1;;l++)if(l!==p&&!L.includes(l)&&prime(l)){
   if(leg(p,l)!==(k===masks?-1:1))continue;
   if(!R.every((r,i)=>leg(r,l)===(k===masks||!(((i+1)>>k)&1)?1:-1)))continue;
   L.push(l);break;
  }
 }
 const sig=n=>base(n,S)+"|"+L.map(l=>leg(n,l)).join(",");
 for(let a=1;a<=H;a++)for(let b=a;b<=H;b++){
  if((sig(a)===sig(b))!==(cls(a,p)===cls(b,p)))throw Error([p,H,a,b,S,L]);
  comparisons++;
 }
}
console.log(comparisons);
```
