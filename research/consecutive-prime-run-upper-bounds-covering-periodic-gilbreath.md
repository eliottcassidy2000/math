# Upper bounds for runs of actual consecutive primes: covering, periodicity, and a six-gap certificate

**Proved.** Runs of actual consecutive primes with all ordinary gaps at most H have a finite upper bound independent of height. The Erdős #929 covering function gives a quantitative bound. At H=6 an exact small wheel already rules out 20 vertices above prime 11; globally the sharp maximum is 24, from 2 through 89. For the four-phase Gilbreath branch, independent of the gap cap, actual runs through X have length at most (1.575+o(1)) log X unconditionally and at most (1.5+o(1)) log X on RH. The four-phase bound is not a bound on the branching component or a proof of Gilbreath.

## A covering theorem bounds the length of small-gap runs

Write S(H) for the least y at which H consecutive integers can be covered by one residue class per prime p≤y, as in [Erdős #929](https://www.erdosproblems.com/search_bib/Er76d/open). Put P=∏_{p≤y}p. The CRT produces a particular forbidden block of H residues repeated every P integers. Once beyond y, all integers in each such block are composite. A run with gaps ≤H cannot cross even one block: crossing H consecutive composites would require a gap at least H+1. Its span beyond y is therefore at most P−H−1. At most π(y) exceptional prime vertices lie at or below y. In particular its number of vertices is bounded by P+π(y).

The [Ford–Green–Konyagin–Maynard–Tao covering theorem](https://arxiv.org/pdf/1412.5029), equation (1.2), gives Y(y) ≫ y log y log₃ y/log₂ y, where Y is the inverse of S and logᵣ denotes iterated logarithm. Inverting and using log P~y, the number of vertices in **any** run with ordinary gaps ≤H is at most
    exp(O(H log₂ H/(log H log₃ H))).
The input is a covering with a fixed period, not merely the existence of one large prime gap. A sharper certificate can keep *all* the gaps of the wheel rather than the single marked block used here.

## Exactly what a finite wheel can decide

For n≥2 and H fixed, use the wheel Q=∏_{p≤n}p. Link successive reduced residues in its full periodic integer set when their difference is at most H. Then:

1. Any actual n-prime run above n with gaps ≤H must lie in one component with at least n vertices. This is unconditional: it cannot cross a gap between successive allowed residues larger than H.
2. Conversely a wheel component with at least n vertices gives n increasing allowed offsets with gaps ≤H. Every p≤n omits a residue by construction, and a prime p>n cannot be covered by n offsets. To obtain **consecutive** primes under Dickson, choose a distinct fresh prime larger than both n and the diameter for each omitted interior offset. Force those offsets to be composite by CRT, preserving admissibility of the marked forms. Thus a positive finite test implies arbitrarily late occurrences under Dickson. The same argument works for an exact prescribed gap word if it is itself present in the wheel; the component-size test alone does not enforce its pattern.

This separates the wheel obstruction from the prime-realization theorem. In particular Green–Tao's unqualified prime progressions do not settle [Erdős #141](https://www.erdosproblems.com/141): even when marked offsets are prime, omitted offsets must be composite.

### Ordinary gaps at most six

Modulo 210 the only length-20 components with gaps ≤6 start at 11 and 121. Both contain all eleven residue classes modulo 11, a property unchanged by translation. Hence any interval after 11 containing twenty consecutive primes with gaps ≤6 would have to retain one entire component but would contain a multiple of 11. There is no such run above 11. Checking the small boundary separately gives the exact global 24-prime example consisting of every prime from 2 through 89; 89→97 has gap 8. A run above 11 reaches the bound at 13,…,89.

At later starting heights the wheel through 19 has exactly 32 length-19 components per period, forming six distinct offset patterns, in three reversal pairs. At least one explicit pattern is
    0,6,10,16,22,28,30,36,42,46,48,52,58,60,66,70,72,76,78
with unit start 14821 modulo 9699690. Thus 19 is sharp arbitrarily far out **conditional on Dickson**. The wheel at 11 alone proves the upper bound; the wheel at 19 is used to certify admissibility of its equality cases.

Replay both claims:
```js
function components(primes,H){
  let Q=1,U=[0];
  for(const p of primes){
    const V=[];for(let k=0;k<p;k++)for(const x of U)
      if((k*Q+x)%p)V.push(k*Q+x);
    Q*=p; U=V;
  }
  const N=U.length;let at=0;
  const gap=i=>(U[i]-U[(i+N-1)%N]+Q)%Q||Q;
  while(at<N&&gap(at)<=H)at++;
  if(at===N)return null;
  const out=[];let run=[];
  for(let j=0;j<=N;j++){
    const k=at+j,x=U[k%N]+Math.floor(k/N)*Q;
    if(run.length&&x-run[run.length-1]>H){out.push(run);run=[];}
    run.push(x);
  }
  return {Q,out};
}
const a=components([2,3,5,7],6).out, M=Math.max(...a.map(x=>x.length));
const top=a.filter(x=>x.length===20);
if(M!==20||String(top.map(r=>r[0]))!=="11,121"||
  top.some(r=>new Set(r.map(x=>x%11)).size!==11))throw Error("upper");
const b=components([2,3,5,7,11,13,17,19],6).out.filter(r=>r.length===19);
if(b.length!==32||new Set(b.map(r=>r.map(x=>x-r[0]).join())).size!==6)throw Error("templates");
```

## Actual four-phase runs: height versus length, and a tail bound

Use the [deterministic Gilbreath component](https://github.com/eliottcassidy2000/math/commit/ad3e74f61f65d9709dbd1c4caaa6c6bb8dd90fcc) whose half-gaps cycle g,g+d,g,g−d (any rotation). The period stride is 8g. If ℓ≥7 does not divide g, there can be at most 3ℓ−3 such vertices strictly above ℓ, independent of amplitude and phase. Thus for n vertices whose first prime exceeds n, the primorial
    Q_n = 15 ∏_{7≤ℓ≤(n+2)/3, ℓ prime} ℓ
divides g. It has log Q_n=(1/3+o(1))n. For a block starting earlier, discarding the initial vertices at primes ≤n removes at most π(n)=o(n) and gives the same leading exponent.

If consecutive prime gaps through X are O(X^(θ+o(1))), then g≤X^(θ+o(1)) from an actual gap 2g in the block. Therefore n≤(3θ+o(1))log X. [Baker–Harman–Pintz](https://doi.org/10.1112/plms/83.3.532) gives θ=0.525; [Dudek–Grenié–Molteni](https://arxiv.org/abs/1503.05403) gives θ=1/2 on RH. Consequently a family of these runs beating (1.5+ε)log X at arbitrarily large X would disprove RH. RH implies the stated upper bound, not its converse and not the whole Gilbreath conjecture. In the constant-gap progression branch the same proof uses a single progression and a forced primorial through n, replacing the coefficient 3 by 1; for genuinely alternating two-gap runs two progression lanes give coefficient 2.

There is an unconditional stronger *typical* bound. In [X,2X], with n≥5 and n<X, sum the first four-gap spans over all starts: each prime gap is counted at most four times, and the final endpoint is ≤2X+O(X^.525). Every start of an n-vertex four-phase run contributes exactly 8g≥8Q_n to that sum. Therefore the number of such starts is ≤(X+O(X^.525))/(2Q_n). By the prime number theorem, for every ε>0 all but a vanishing fraction of prime starts in [X,2X] have no such run of (3+ε)log log X vertices. This conclusion uses the actual partition of the number line into consecutive prime gaps, not a model of their independence.

The remaining transfer is clear: to use a periodic-rail bound on the general Gilbreath question, one needs a proof that a dangerous leading-cell configuration contains a sufficiently long periodic piece or some other piece with a comparable forced stride. Neither the wheel automaton's branching component nor unrestricted Gilbreath gives that implication today.
