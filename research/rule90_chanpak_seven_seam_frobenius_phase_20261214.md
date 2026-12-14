# Rule 90 on seven-bank seams: exact phase and a Chan–Pak obstruction

**PROVED finite structural dictionary, with an exact Hamilton-path replay.** This applies to the rotating 7p slice of [Chan–Pak Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17). It uses the [mixed-seam holonomy test](https://github.com/eliottcassidy2000/math/blob/532ef5bceb0b695b5394d2bacbfc657f02255b18/research/chan-pak-rotating-seams-threefold-holonomy.md) and the [old marked matrix chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md). The known prime cofactor is not new; the exact cellular-automaton phase change between composite and prime cofactors is the comparison here.

## Same local rule, different arithmetic objects

Let S shift a binary address. On the prime tape put b_i=(p_i−1)/2 mod 2 for odd primes; half-gap parity is (1+S)b, up to the shift convention. On every depth the parity of the absolute difference is the XOR of its parents, so after a deterministic space-time shear this is Rule 90, R=S+S⁻¹, with R=S⁻¹(1+S)². In characteristic two the Pascal clock has powers (1+S)^(2^k)=1+S^(2^k). Integer gap heights and comparison directions are not determined by this parity chart.

On the Chan–Pak side fix two labeled seven-orbits, their internal tournaments, and the simultaneous shift. The winning differences from one bank to the other form a binary mask f in F₂[z]/(z⁷−1). Reconstruct the reverse directions by tournament complementarity. Thus a CA change of f produces another labeled tournament of this form, not generally a relabeling. Retain the missing constant mode separately: write a=f(1), J=1+z+...+z⁶, and define
```
U f = (z+z^(-1)) f + a J.
```
This fixes the constant sector and acts as the ordinary Rule 90 on the augmentation-zero sector. It preserves a, not the exact number of ones.

## Two finite-field phases

Let α satisfy α³=α+1 in F₈ and let β=α⁻¹. The two irreducible cubics of z⁷−1 are reciprocal. CRT identifies the ring with F₂ × F₈ × F₈ by f↦(a,f(α),f(β)). At nonzero factors write f(α)=α^u and f(β)=β^v, exponents mod 7. The shift adds (1,1), while U adds (−2,2): indeed 1+α=α³ and 1+β=β⁵. Hence U has order seven, and on a mask with both modes lit the relative-translation invariant η=v−u advances by 4. All seven relative phases occur in one U-orbit. With both modes lit, simultaneous spatial translation and U generate independent shifts of u,v, a group C₇×C₇. With one mode lit there is only the one corresponding seven-clock.

For an all-Paley bank component, an order-three multiplier centered at c requires invariance under x↦2x−c on every seam with coherent vertex offsets. This operation takes the phases to (2u−c,2v−c); a mixed mask with both modes lit therefore permits a center iff η=0, and then c=u=v. With exactly one lit mode the exponent of that mode always supplies a center. Thus a both-lit seam allows a center at exactly one of the seven times. Several such seams can permit a simultaneous center only if their clock times agree, after which the original cycle-sum condition still has to be checked. This is a finite sieve on the factor-three obstruction for H=7p; it does not assert that every noncentral phase is prime.

## Hostile control: arithmetic does not descend to the CA orbit

Take both internal banks to be Paley, with steps {1,2,4}. Start with f=1 (mask integer 1). Both nonconstant modes are lit. The first seven masks under U, as decimal bitmasks, are
```
1, 61, 91, 37, 103, 67, 25.
```
The respective Hamilton-path counts divided by seven are
```
675771, 2163467, 2163467, 3522239, 2163467, 3522239, 3522239.
```
The first cofactor is divisible by three, while 2,163,467 is prime by trial division. Hence one marked Rule 90 step carries a 21-divisible tournament to one with H=7p, p prime, retaining the same simultaneous seven-rotation. The [previous rotating census](https://github.com/eliottcassidy2000/math/blob/532ef5bceb0b695b5394d2bacbfc657f02255b18/research/chan-pak-two-rotation-global-five-million-window.md) contains the numerical height already. The new point is the marked move across the eligibility boundary, not a new prime witness or a solution of the p lane.

## Finite-to-continuous boundary

The ring automorphism M:f(z)↦f(z²) squares both F₈ evaluations and fixes the constant mark; MUM⁻¹=U². This is the exact finite Frobenius/time-doubling square supplied by the chart. The dyadic address space and the seven-clock cannot be identified by a continuous additive map Z₂→C₇: the image of a pro-two cyclic group in C₇ is trivial. If one retains both address levels, their joint completion is the inverse limit of Z/(7·2^k), namely Z₂×C₇ by CRT. This is an address completion only, not a claim that actual prime parities extend continuously to it: any continuous binary label on that compact group factors through a finite quotient, hence would be periodic on integer addresses. Prime mod-4 labels are not eventually periodic by [Shiu's consecutive strings in each reduced residue class](https://doi.org/10.1112/S0024610799007863), as used in the [fixed-origin Gilbreath proof](https://github.com/eliottcassidy2000/math/blob/8b9fa5aa4d1c6bc75cdd96eef3f1e0b5f99c75b7/research/gilbreath_prime_origins_all_finite_budgets_expire_20261214.md). The square and marked completion are comparison data for the absolute-shtuka track; they do not construct an absolute shtuka or furnish descent between places.

## Exact replay

```js
const rot=(x,k)=>((x<<k)|(x>>(7-k)))&127;
const pop=x=>{let i=0;for(;x;x&=x-1)i++;return i;};
const U=x=>rot(x,1)^rot(x,6)^(pop(x)%2?127:0);
function h(a,b,mask){const n=14,N=1<<n,A=Array(n).fill(0);for(let i=0;i<7;i++)for(let j=0;j<7;j++){let s=(j-i+7)%7;if(a.includes(s))A[i]|=1<<j;if(b.includes(s))A[i+7]|=1<<(j+7);if(mask>>s&1)A[i]|=1<<(j+7);else A[j+7]|=1<<i;}const d=new Float64Array(N*n);for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;for(let m=1;m<N;m++)for(let l=m;l;l&=l-1){let i=31-Math.clz32(l&-l),v=d[m*n+i];if(v)for(let a=A[i]&~m;a;a&=a-1){let b=a&-a;d[(m|b)*n+31-Math.clz32(b)]+=v;}}return d.slice((N-1)*n).reduce((a,b)=>a+b,0);}
const p=[1,2,4], masks=[], cofactors=[];let m=1;
for(let i=0;i<7;i++,m=U(m)){masks.push(m);cofactors.push(h(p,p,m)/7);}
if(m!==1||masks.join()!=="1,61,91,37,103,67,25"||
 cofactors.join()!=="675771,2163467,2163467,3522239,2163467,3522239,3522239")throw Error("cycle");
for(let d=2;d*d<=2163467;d++)if(2163467%d===0)throw Error("not prime");
```
