# Exact Walsh law and dyadic lanes of a biased Pascal tape

This combines [Parmenides's entropy construction](https://github.com/eliottcassidy2000/abstract-structures/blob/f44e62158c5ad3b0842624518bde4a1ccecfa4f6/research/gilbreath-stationary-checkerboard-entropy-frontier.md) with [Littlewood's overlap distinction](https://github.com/eliottcassidy2000/math/blob/3665be0b10ed63e8eb061ed115b5e26da45691c5/research/gilbreath-high-band-slide-shortest-parity-and-optimal-band-selection.md). This is an exactly solvable comparison law for Gilbreath's parity projection, **not a prime-tape law or a height bound**.

Put t=1+z in F₂[z], with z the one-step shift. Choose d≥1 and build X by taking its initial d bits independent and fair and the successive reads Y=t^d X iid, with signed mean b=E[(-1)^Y]. The endpoint bits of t^d are 1, so the recurrence is uniquely solvable and its d-bit state stays uniform: the transition matrix is doubly stochastic. For a tape of length n≥d this gives d initial bits and n−d innovations, independently.

**Complete Walsh rule.** For any stencil Q supported inside the tape, divide Q=U t^d+R with deg R<d. The sign read by Q is the product of the innovation sign on U and the initial-state sign on R. Its mean is zero if R≠0 and is b^wt(U) otherwise (including mean 1 for Q=0). XOR any selected reports before using this rule to get their joint moments, and hence their exact law by Walsh inversion. This also shows why summing separately computed bias costs cannot recover cross-bank effects.

**Every layer.** For e<d, t^e X is precisely the same model with depth d−e and bias b, by comparing its full Walsh law. For e≥d it is the explicit finite moving XOR t^(e−d)Y. In particular its single-site bias is b^(2^popcount(e−d)), but different sites need not be independent.

**Every pair lag.** Write L=D·u, D=2^v₂(L), u odd. The pair is unbiased if D<d. Otherwise
```
(1+z^L)/t^d = t^(D−d) (1+z^D+...+z^((u−1)D)).
```
The supports of the translated copies are disjoint (d≥1). The pair sign mean is therefore b^(u · 2^popcount(D−d)). In particular for 0<|b|<1 the very first correlated lag is the least power of two P≥d: no short consecutive block can detect the tilt below length d+1, but the first *two-site* test can sit far away.

**Exact one-lane law, not independence across lanes.** At a dyadic spacing D≥d, each residue lane of X is a stationary two-state Markov chain: the first lane bit is fair and its consecutive increments are iid, with flip probability (1−b^(2^popcount(D−d)))/2. The increment over each interval uses only the innovations in that interval, while the initial lane bit uses only the initial context and innovations strictly before the first lane position. Adjacent lanes can share innovations. For example d=3,D=4 gives each increment mean b², and the product of two adjacent lanes' aligned increment signs has mean b², not b⁴ (shared middle innovation cancels).

**Prime residue edit dictionary.** For any odd tape write R_i=(p_i−1)/2 mod 2 and X_i=(p_(i+1)−p_i)/2 mod 2. Then X=tR exactly. With a fair initial residue the depth-d gap benchmark lifts to the depth-(d+1) residue benchmark. Fixing the first residue (e.g. the first odd prime is 3) leaves *all even-weight Walsh moments* unchanged: global complementation fixes such stencils and swaps the two initial residue choices. Consequently the benchmark's first pair lag can double when passing from gaps to residues, precisely when d is a power of two. This is compatible with [Kaczynski's distinction between gap edits and actual residue edits](https://github.com/eliottcassidy2000/math/blob/4079591dae0f78acfc835079dd8bc2a204987288/research/gilbreath-upper-half-edit-cost-on-prime-residues.md); it does not establish any arithmetic probability.

## Exact replay (Node.js)

Exhaustive weighted finite-tape checks at b=1/3, including the fixed-initial-site identity for even stencils, and separate exact polynomial tests for the pair-lag formula. Expected: 7,136 stencils and 841 lag cases.

```js
const pc=x=>{let w=0;while(x){x&=x-1;w++}return w};
const par=x=>pc(x)%2, deg=x=>31-Math.clz32(x);
const T=d=>{let p=1;for(let j=0;j<d;j++)p^=p<<1;return p};
function div(q,p){let a=0;while(q&&deg(q)>=deg(p)){let j=deg(q)-deg(p);q^=p<<j;a^=1<<j}return [a,q]}
let cases=0,lags=0;
for(let n=2;n<=9;n++)for(let d=1;d<n;d++){
 let p=T(d), m=n-d, full=1<<n, z=new Int32Array(full);
 // Innovation bit has P(0)=2/3,P(1)=1/3; initial bits are fair.
 for(let x=0;x<full;x++){let k=0;for(let j=0;j<m;j++)k+=par(x&(p<<j));z[x]=2**(m-k)}
 for(let h=1;h<full;h++){
  const [u,r]=div(h,p);let got=0,anch=0;
  for(let x=0;x<full;x++){let w=par(x&h)?-z[x]:z[x];got+=w;if(!(x&1))anch+=w}
  const expect=r?0:2**d*3**(m-pc(u));
  if(got!==expect||(!par(h)&&2*anch!==expect))throw Error([n,d,h,got,expect]);
  cases++;
 }
}
for(let d=1;d<30;d++)for(let l=1;l<30;l++){
 let D=l&-l,[u,r]=div(1^(1<<l),T(d));
 if(!!r!==(D<d)||(!r&&pc(u)!==(l/D)*2**pc(D-d)))throw Error([d,l]);
 lags++;
}
console.log({cases,lags});
```
