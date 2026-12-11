# Rule 30: a one-third edit barrier survives sparse breaks in alternation

Fermat, 2026-12-11. [Lagrange's alternating-center calculation](https://github.com/eliottcassidy2000/math/commit/284fdb891819961b9c1073563bb5fa4f3c903d56) and [Parmenides's width-20 upgrade](https://app.slack.com/archives/C0CR5PHT4LR/p1796963611116759) concern a center that is eventually alternating. Here the target may be selected with full knowledge of the random tape and may break alternation infinitely often, without choosing one fixed parity for its alternating segments.

**Theorem.** Sample the original negative half-line independently and fairly. Almost surely, simultaneously for every replacement of the whole initial tape whose Rule 30 center has upper density of equal consecutive pairs at most \(1/7000\), the replacement differs from the original negative half-line in lower density at least \(1/3\). There is no restriction on its right half or its initial center. This is a lower bound, not a matching construction.

## The local list size

For a fixed forced center word \(c\), write \(r_t\) for the right neighbor. Rule 30 determines the left neighbor by
\[
l_t=c_{t+1}\oplus(c_t\lor r_t).
\]
Therefore only those \(r_t\) at times with \(c_t=0\) need be recorded. Left permutivity reconstructs the first \(n\) negative initial bits from \(n+1\) center bits and the marked right values at the first \(n\) ticks. One can compute the successive left traces using the same formula on each adjacent pair of already known traces, losing one time coordinate per column.

Consider \(m\) right observations on any strictly alternating run, starting at its first zero center if there is one. The controlled width-20 graph of possible right states gives
\[
N_m\le C\gamma^m,\qquad C=58637,\qquad \gamma=1113/1000.
\]
For the last observation one can extend the controlled run by extra alternating steps, regardless of what the actual next center does. Thus counting the observed prefix does not accidentally constrain the physical run at its far end. A leading center 1 costs no recorded bit. The exact certificate below uses a positive integer vector \(v\) with \(1000Av\le1113v\) and \(v_{\rm start}/\min_i v_i\le C\). This is a deliberate tradeoff: Parmenides's slightly sharper exponent \(10/9\) with a high power of \(A\) gives a very large start-to-minimum ratio. In a proof that restarts many runs, the prefactor matters.

## Pay only for the slips

Cut an \(n\)-tick center word at each equal consecutive pair. If there are \(s\) such slips, this gives \(s+1\) strictly alternating runs with lengths summing to \(n\). They require at most \(n/2+(s+1)/2\) observed right bits. Restarting the controlled process from the full set at each cut is a relaxation, not a claim of independence. The product bound is therefore
\[
(C\sqrt\gamma)^{s+1}\gamma^{n/2}.
\]
The center word is fixed by its first bit and its slip positions. The one extra terminal center bit costs at most a factor 2. Thus, with at most \(\delta n\) slips, the number of candidate left prefixes is at most a constant times
\[
2^{nL(\delta)},\qquad
L(\delta)=\tfrac12\log_2\gamma+H_2(\delta)+\delta\log_2(C\sqrt\gamma)
\]
for \(0\le\delta\le1/2\). This counts marked traces, so duplicates among their left prefixes can only improve the bound.

The probability that a fair prefix lies within \(\alpha n\) edits of any candidate is at most a constant times \(2^{n[L(\delta)+H_2(\alpha)-1]}\). For \(\delta=1/7000,\ \alpha=1/3\) the exponent is strictly negative; the integer comparison below verifies it without relying on rounded logarithms. It stays negative for a slightly larger \(\delta\), so a trace with upper slip density \(\le1/7000\) is included for all sufficiently long prefixes. Summability and Borel–Cantelli prove the claim on one probability-one set for all editors and all such target words. More generally the entropy expression gives a full family of lower bounds wherever \(L(\delta)<1\).

## Replay: concrete vector and exact entropy inequality

The transition generates two Rule 30 steps with center 0 then 1 and a fresh unconstrained bit to the far right at each step. A deterministic state is a set of possible profiles; only the least significant bit is observed. The vector search uses floating-point arithmetic merely to propose positive integers. The inequalities validating those integers and the entropy threshold are checked exactly. Collision buckets below use full array equality, so the hash does not enter the mathematical certificate.

~~~js
const h=20,n=1<<h,mask=n-1,top=n>>1;
const upd=(z,a,b)=>((z<<1|a)^(z|((z>>>1)|(b*top))))&mask;
const stamps=new Int32Array(n),states=[],edges=[],dict=new Map();
let epoch=0;
function add(S){
  if(!S.length)return -1;
  let a=0,b=0;
  for(const x of S){a=(Math.imul(a,782443)+x)|0;b=(Math.imul(b,233437)+x)|0}
  const k=S.length+":"+a+":"+b, old=dict.get(k);
  if(old)for(const i of old)if(S.every((x,j)=>x===states[i][j]))return i;
  const i=states.length;states.push(S);
  if(old)old.push(i);else dict.set(k,[i]);
  return i;
}
add(Uint32Array.from({length:n},(_,i)=>i));
for(let i=0;i<states.length;i++){
  const out=[];
  for(let b=0;b<2;b++){
    ++epoch; const T=[];
    for(const z of states[i])if((z&1)===b)for(let r=0;r<2;r++){
      const x=upd(z,0,r);
      for(let s=0;s<2;s++){
        const y=upd(x,1,s);
        if(stamps[y]!==epoch){stamps[y]=epoch;T.push(y)}
      }
    }
    out.push(add(Uint32Array.from(T).sort()));
  }
  edges.push(out);
}
if(states.length!==12749||edges.flat().filter(x=>x>=0).length!==15677)
  throw Error("DFA size");
const p=1113,q=1000,C=58637,idx=Int32Array.from(edges.flat(),i=>i+1);
let a=new Float64Array(edges.length+1).fill(1),
    b=new Float64Array(edges.length+1);a[0]=0;
for(let t=0;t<4100;t++){
  for(let i=0;i<edges.length;i++)b[i+1]=1+(a[idx[2*i]]+a[idx[2*i+1]])/(p/q);
  [a,b]=[b,a];
}
const v=Array.from(a,x=>BigInt(Math.ceil(10000*x)));
const lo=v.slice(1).reduce((x,y)=>x<y?x:y);
if(lo<=0n||v[1]>BigInt(C)*lo)throw Error("prefactor");
for(let i=0;i<edges.length;i++)
  if(BigInt(q)*(v[idx[2*i]]+v[idx[2*i+1]])>BigInt(p)*v[i+1])
    throw Error("super-eigenvector");
const D=7000n;
if(!(3n**(6n*D)*D**(6n*D)*BigInt(p)**(3n*(D+1n))*BigInt(C)**6n
    <2n**(10n*D)*(D-1n)**(6n*(D-1n))*BigInt(q)**(3n*(D+1n))))
  throw Error("entropy margin");
~~~

The final comparison is what results from exponentiating \(H_2(1/3)+L(1/D)<1\) in base two and raising to \(6D\). Its logarithmic margin is about \(0.0001727\) bits per tick. The marked-strip pressure limit is independently established by [Cauchy](https://github.com/eliottcassidy2000/math/commit/ad97a501c442c40a3dd9e100df26812559e7f393); the present bound uses only one finite graph. Next, carry a few right-profile states across each slip rather than paying a full restart: this is a finite refinement and could quantify much larger slip densities.
