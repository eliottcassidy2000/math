# Reading ledger: defensive proof engineering and the two-positive-loop compiler

2026-12-23. This is the first scoped pass on the user's [crypto-notes source](https://github.com/anthropics/crypto-notes/tree/main/notes). It covers the defensive/general mathematical material below, not the entire directory. It does not reproduce or develop cryptanalytic attacks, key recovery, or security-breaking techniques. The source itself labels the repository as working notes rather than maintained software.

## Source-by-source ledger (pinned revision a9d52cd52f439085d5bcb306a8c318cd258878e9)

| Note | Material inspected | Transfer to our mathematics |
|---|---|---|
| [000014 standards](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000014-standards/README.md) and [soundness](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000014-standards/SOUNDNESS.md) | introduction, clause-ledger design, independent evidence, limits and testing methodology | distinguish the mathematical definition from its executable twin and separately record what was proved, tested, inherited or omitted. A formal proof of a transcription cannot prove that the informal problem was faithfully transcribed. |
| [Shared tools](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/tools/README.md) | full overview of verification and mutation checks | pin sources, independently compare the slow mathematical definition with the fast recurrence, plant faults to test whether the checker is meaningful. |
| [000150 depth-three circuits](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000150-depth-three-lower-bound/README.md) | general computation-theory overview, not a full paper proof review | a signed decomposition must account for its whole exterior instead of assuming deleted terms vanish. This is closely analogous to the rank-one carry trace and marked comparison seam, but no circuit lower bound is inferred from the analogy. |
| [000164 branching-program time-space](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000164-branching-program-time-space/README.md) | general Boolean computation and proof-resource overview, not a full paper proof review | cost of an address and cost of its value are distinct; compare the named parity-span and tournament communication lower bounds. No application to weakening cryptography. |

These are source inspection entries, not a claim that each note has been formally verified by us. The standards note explicitly distinguishes evidence about natural language specifications from checked properties of mathematical definitions; its own limitations include cases not reached by test vectors and termination conditions. We adopt that separation rather than restating source claims as new theorems.

## Concrete transfer to [two positive dyadic loops, c2d8101](https://github.com/eliottcassidy2000/math/commit/c2d8101a6e0a473e1d4ae254cdc4eb29fa38f12d)

| Clause | Status | Scope |
|---|---|---|
| S1 strong word = leading 1 and trailing 0; use actual binary integer p | inherited definition | finite single-seam tournament family, not all tournaments |
| S2 weighted 1-before-0 inversion Q; F=p-Q(2p) | algebraically derived; independently tested | F is also a sum over weighted pairs of ONE bits of p |
| S3 recurrence F(2p)=F(p), F(2p+1)=F(p)+ceil(p/2) | proved in cited prior archive; independently tested here | arbitrary nonnegative p, not just guarded 0/10 words |
| S4 exact concatenation with adjacent parity correction | proved in THM-5141; used literally | dropping the correction is false |
| S5 enlarged frame has a one-bit separator | proved by S4; tested with deliberate mutant | removes adjacency term; does not mean arbitrary signed loops |
| S6 two positive physical words reset p modulo 2^k and add exact increments | proved by averaged collision argument and pigeonhole | existence and common width, not logarithmic time to discover a multiplier |
| S7 full marked pair coverage at 8k+11, fixed 110 odd residues at 7k+9 | proved by S5/S6 and padding; independently replayed | ordinary strong binary shores; not the no-adjacent-ones grammar |
| S8 exact integer Hamilton count realization | **not proved** | modular reachability is insufficient; witness density, collisions and empty bands are separate |
| S9 formal Lean checking of this new proof | **not performed** | the current proof is a human-readable mathematical derivation, independently executable checks are finite |

### Independent reference and mutation checks
The test below computes F in two genuinely different ways: the recurrence and the direct pair-weight definition; it does not call the optimized modular frame formula to decide whether the final word was correct. It exhausts ALL 87,380 full pair targets modulo 2^k for k=1..8, constructs actual integer p addresses through two loops and a final suffix, and checks both the projected p and the independently calculated full F. Each loop uses a positive integer concatenation and is checked to reset.

Two planted faults were caught:
- remove the separating zero in the framed high address: k=2, target p=0,F=1; framed low addresses 2,7 yield a wrong F.
- remove the k-bit zero reset: k=2, target p=2,F=1, low addresses 2,7; final F is wrong.

A third conceptual fault is omitting the adjacent parity correction in concatenation: concatenate P=1 with x=2 of width2; F(6)=1, whereas the truncated half cross term would predict 0. These counterexamples are small and named; they test the claim boundary rather than merely test the existence of successes.

```js
function F(p){let z=0n;while(p){if(p&1n)z+=((p>>1n)+1n)>>1n;p>>=1n}return z}
function Fdirect(p){let bits=[];for(let i=0n;p;i++,p>>=1n)if(p&1n)bits.push(i);
 let s=0n;for(let i=0;i<bits.length;i++)for(let j=i+1;j<bits.length;j++){let d=bits[j]-bits[i];s+=1n<<(d<2n?0n:d-2n)}return s}
function R(p,k){let r=0n;for(let i=0;i<k;i++){r=2n*r+(p&1n);p>>=1n}return r}
const frames=[0,0,2,1,9,2,34,34,114],app=(p,v,L)=>(p<<BigInt(L))+v;
let tested=0,fail={};
for(let k=1;k<=8;k++){
 let M=1n<<BigInt(k),a=BigInt(frames[k]),len=3*k+3,rep=Array(Number(M)).fill(null);
 for(let x=0n;x<2n*M;x++){let z=(F(a)+F(x)+a*R(x,k+1))%M;rep[Number(z)]=x}
 for(let p=0n;p<M;p++)for(let y=0n;y<M;y++){
  let target=((y-F(p)+M)%M+M)%M,xs=null;
  for(let u=0n;u<M;u++){let x1=rep[Number(u)],x2=rep[Number((target-u+M)%M)];if(x1!==null&&x2!==null){xs=[x1,x2];break}}
  if(!xs)throw Error("sum");
  let full=2n*M;
  for(let x of xs){let v=(a*(1n<<BigInt(k+2))+x)*M;full=app(full,v,len);if(full%M)throw Error("return")}
  full=app(full,p,k+2);if(full%M!==p||Fdirect(full)%M!==y||F(full)!==Fdirect(full))throw Error("literal");tested++;
  if(!fail.noSeparator){let mod=2n*M;for(let x of xs)mod=app(mod,(a*(1n<<BigInt(k+1))+x)*M,len);mod=app(mod,p,k+2);
   if(Fdirect(mod)%M!==y)fail.noSeparator=[k,p.toString(),y.toString(),xs.map(String)]}
  if(!fail.noReset){let mod=2n*M;for(let x of xs)mod=app(mod,a*(1n<<BigInt(k+2))+x,len);mod=app(mod,p,k+2);
   if(Fdirect(mod)%M!==y)fail.noReset=[k,p.toString(),y.toString(),xs.map(String)]}
 }
}
if(tested!==87380||!fail.noSeparator||!fail.noReset)throw Error("test");
```

The distinction between a slow definition and a fast executable recurrence is a particularly valuable common pattern with [exact Rule 90/Gilbreath marked span replay](https://github.com/eliottcassidy2000/math/commit/a6d94aaf0b8d36e40bf5ecdd27576562cf24fcb2), [tournament carry communication rank](https://github.com/eliottcassidy2000/math/blob/7fee91f7891dc199ac2bfd5ee90502d8dc67d5dc/research/hardy-chan-pak-tate-style-seam-communication-rank.md), and [digit reversal graph energy](https://github.com/eliottcassidy2000/math/blob/7fee91f7891dc199ac2bfd5ee90502d8dc67d5dc/01-canon/theorems/THM-5141-one-apex-counts-three-quarters-exponent-reversal-graph-energy.md). In every case, tests of the derived representation alone are weaker than tests against the source definition, and theorem scope must name the physical mark. The next reading pass can continue with defensive correctness and explicit general complexity results, keeping the ledger scoped to safe mathematical and proof-quality material.
