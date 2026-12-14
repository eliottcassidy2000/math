# Rule 90 as a real height slope, and a sevenfold tournament trace

Status: exact for the specified difference and marked switching models. Neither the prime conjecture, the Chan–Pak realization conjecture, nor an absolute-shtuka construction follows.

## 1. A second appearance of the same Rule 90 tape

Write A(x)_i=|x_{i+1}-x_i| and D=1+S over F₂, where (Sx)_i=x_{i+1}. It is immediate that A^t(x) mod 2 = D^t(x mod 2) for integer inputs. A less obvious occurrence: for a nonnegative background b with max B and any binary pulse pattern u, the coefficient of H in the *actual real height* A^t(b+Hu) is D^t u, on the entire ray H>2^t B. In fact all its entries are affine on that ray, with intercept of magnitude at most 2^t B.

Proof. At t=0 the slopes are u and intercepts are b. Two affine parents with equal slopes give slope zero and intercept the absolute difference of their intercepts. With different binary slopes, the sign of their difference on H>2^(t+1)B is the sign of the difference of the slopes. The child has slope one and its intercept is the larger-slope parent's intercept minus the other's. Both rules bound the child intercept by 2^(t+1) B. Their slope update is exactly XOR. The elementary estimate |A^t(b+Hu)-H D^t u| ≤ 2^t B also holds at every H≥0, since A is 2-Lipschitz in the max norm and A^t(Hu)=H D^t u.

For a distinguished spike at index j and a left apex at depth d, its slope is binomial(d,j) mod 2. This follows by expanding (1+S)^d. In particular d=2^k−1 has every coefficient one, while d=2^k has only the two ends: the middle spike is invisible to the leading term at d=2^k yet visible at d=2^k−1. This is about the real slope, not just the parity of the height.

## 2. Fixed residue palettes cannot exclude the moving middle

Let g_i=p_{i+1}−p_i be the actual prime gaps starting at 2 (zero-based indexing for gaps). Fix any finite prefix, any integer modulus M≥1, and any unbounded prescribed sequence of target heights H_k>0. There is one nonnegative integer gap tape with that prefix, with every gap congruent to g_i mod 2M, and with height ≥H_k at the left apex of infinitely many depths d_k=2^{m_k}−1. The newly inserted spike at each stage can be at the middle j_k=2^{m_k−1} of its causal interval. Choose m_k far enough that j_k>d_{k−1} and beyond the untouched prefix, and use a sufficiently large positive multiple of 2M for the increment. Section 1 gives slope one, so some such multiple works; nothing later changes the previous apex. Every finite bank of prime residue labels at top is preserved by the corresponding cumulative gap sums. All left-wall values stay odd, because the first gap remains 1 and all later gaps are even.

This is not a prime counterexample. The reconstructed input is an increasing sequence of odd integers after 2, not an enumeration of primes. In particular the perturbation does not preserve consecutiveness, any proven height cap, or comparison signs. It isolates the missing ingredient: bounded residues alone cannot supply the integer-height control in the moving middle. For fixed finite r, using increments tending to 0 modulo every fixed power of two while going to infinity in the real metric gives the discrete/continuous separation. Even the one-step operation on nonnegative integers has no continuous unmarked 2-adic extension: |2^s−1| tends to −1 in Z₂ as the input pair tends to (0,1), where the integer output is 1.

## 3. Exact p/7p trace, but not a Chan–Pak path-count decoder

Let m be odd and let marks on a cyclically ordered m-vertex set be x_i in F₂. Switch a tournament by reversing all arcs with one marked and one unmarked endpoint. On its marked rim the edge flips are Dx. Modulo complement of x, this is an isomorphism onto the even-parity edge words: the kernel is the constants and the image has the requisite dimension. Updating marks by D updates the edge trace by D too. This does not require an oriented Hamilton cycle.

For m=7p, with p odd, the parity trace C(x)_i=sum_{j=0}^6 x_{i+jp} commutes with D. Repeat a length-p word seven times by I. Then CI=1 and the kernel of C has dimension 6p. Multiplication of the site index by 2 defines F by (Fx)_{2i}=x_i. C commutes with this F between the two sizes, and FD=D²F on each (F S = S² F). The kernel is a genuine invisible dynamical sector: any difference in it stays invisible in the coarse trace for all future times. The polynomial-coordinate version is Frobenius a(z)↦a(z)² in the finite étale ring F₂[z]/(z^m−1); the update is multiplication by 1+z^{-1}. These are different operators. This is characteristic-two comparison data, not mixed-characteristic or global shtuka gluing.

Blindness already applies to integer Hamiltonian-path counts. Start with the order tournament on 0,...,7p−1, and switch at the two vertices 0,p. The difference of the marks has zero trace, hence so do all its rim-edge trace iterates. The original tournament has one path; the switched tournament contains the cycle 0→p→1→0 and has at least three paths. Each cyclic rotation of the directed three-vertex path extends by the usual tournament insertion: prepend if the new vertex beats the first vertex, append if it loses to the last, or find a consecutive transition from a vertex that beats it to one it beats. The three extensions have different relative orders. This is a counterexample to this *observer* determining the Chan–Pak count, not a claim about the unresolved p/7p realization problem. The next useful observer must retain a joint read on the six-sheet difference sector and detect path extensions, not just observe longer on the coarse trace.

## Source boundaries

- [Odlyzko, Iterated absolute values of differences of consecutive primes](https://experts.umn.edu/en/publications/iterated-absolute-values-of-differences-of-consecutive-primes/) for the original difference-array setting.
- [Chan–Pak, Computational complexity of counting coincidences, §6](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf), for the prediction that all odd path counts except 7 and 21 occur; the cyclic observer here is unrelated to proving its conjectured range.
- [Laurent Lafforgue, Introduction to the Langlands programme through Grothendieck’s new geometry](https://www.laurentlafforgue.org/Cours_Lafforgue_Domodossola_juillet_2022.pdf), for an actual positive-characteristic shtuka comparison.
- Seminar starting points: [both Lucas borrow blocks](https://github.com/eliottcassidy2000/math/blob/6de592ae86286fbe1627d87103d6c23793bff3b7/research/hardy_gilbreath_both_borrow_blocks_lucas_trie_terminal_toll_20261214.md) and the [ramified Frobenius atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md). The moving-spike result is not an improvement in the fixed newest-band toll.

## Replay (Node.js)

135 one-spike rays (80 moving, 55 constant); five nested moving-middle spikes with common invisible modulus 240; and 600 sevenfold trace/Frobenius checks. Moderate replay increments are checked directly rather than assuming they exceed the conservative ray threshold at the largest depths.

```js
const A=(x,n)=>{x=x.slice();for(let t=0;t<n;t++)x=x.slice(1).map((b,i)=>Math.abs(x[i]-b));return x;};
const assert=(c,m)=>{if(!c)throw Error(m)};
const primes=[];for(let i=2;primes.length<130;i++)if(primes.every(p=>p*p>i||i%p))primes.push(i);
const g=primes.slice(1).map((p,i)=>p-primes[i]);
let constant=0, linear=0;
for(let r=1;r<=15;r++)for(let j=0;j<=r;j++){
  const b=g.slice(0,r+1),u=b.map((_,i)=>+(i===j));
  const s=A(u,r)[0],K=2**r*Math.max(...b)+1;
  const f=H=>A(b.map((v,i)=>v+H*u[i]),r)[0];
  assert(f(K+30)-f(K)===30*s,[r,j,s]); if(s)linear++;else constant++;
}
const depth=[];
const tape=g.slice();
for(let k=3;k<=7;k++){
  const r=2**k-1,j=(r+1)/2, b=tape.slice(0,r+1);
  const H=30*2**k*100000;
  const s=b.map((x,i)=>x+(i===j?H:0));
  tape[j]+=H;
  const d=A(s,r)[0];
  assert(d>=k,"wall"); assert(tape.every((x,i)=>(x-g[i])%(30*2**Math.min(k,3))===0),"mod");
  depth.push([r,j,d]);
}
const D=x=>x.map((v,i)=>v^x[(i+1)%x.length]);
const trace=(x,p)=>Array.from({length:p},(_,r)=>x.reduce((s,v,i)=>i%p===r?s^v:s,0));
const perm=x=>{const n=x.length;return x.map((_,i)=>x[((n+1)/2*i)%n]);};
let tests=0;
for(const p of [3,5,7,11,13,17])for(let t=0;t<100;t++){
 const x=Array.from({length:7*p},(_,i)=>((Math.imul(i+t,14813)>>>((i+t)%13))^Math.imul(t,i+17))>>>((t+2*i)%15)&1);
 assert(trace(D(x),p).join("")===D(trace(x,p)).join(""),"trace");
 // With D=I+left shift and F permutes coefficient indices by doubling.
 assert(perm(D(x)).join("")===D(D(perm(x))).join(""),"Frobenius");
 tests++;
}
console.log({linear,constant,depth,tests});
```
