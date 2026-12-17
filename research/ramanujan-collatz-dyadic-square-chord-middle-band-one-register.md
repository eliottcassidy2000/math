# One dyadic screen covers the whole late square-chord band

Take the positive shortcut Collatz map, x=507+512u, u=1 mod 3^14, and the forced first nine bits 110110110. A named landing y_t is eligible if it is before the original seed's first height drop, has a fresh possible incoming edge, and x+y_t is a square modulo 4096. This third test is necessary for an **integer square seed-plus-landing chord**; no square requirement is imposed on the reverse rival.

The union over **every time t≥14** is contained, up to finitely many seed exceptions, in an explicit finite dyadic cover of exact relative density

    7736269065238736101184 / 2^76  <  0.102389.

This bounds the actual square-chord fresh pre-drop join set over those times regardless of reverse length. It improves the sum-of-landing-budgets approach without assuming independence of any landing. The code counts one absorbing hit per phase. No statement about what happens after the first drop is made.

## The shared register

A prefix of length t with accumulated odd count k survives the asymptotic forward cutoff iff 3^k>2^t at each earlier prefix (the [uniform late-cutoff proof](https://github.com/eliottcassidy2000/math/blob/f73f21f681e25de73c652ec7d3fdd236cfc42dc3/research/ramanujan-collatz-uniform-late-join-forward-cutoff.md) controls the carry error on every fixed finite horizon). Count t=9 as starting with six odds and one trailing even. With a positive odd step in the history, the number r of trailing even steps determines y_t mod 3: y_t=2·2^(−r) mod 3. If r=0, the named incoming edge is odd and another even parent is always available. For even r>0, y_t=2 mod 3 gives the odd alternative to its even parent. For odd r there is no fresh incoming edge. This is the same suffix criterion as the [single-landing no-fresh-edge paper](https://github.com/eliottcassidy2000/math/blob/894d065c1fceff73756f7511467d73d0da72b415/research/heraclitus-collatz-late-landing-exact-no-fresh-edge-envelope.md).

The next m parity bits at time t are a *bijective* chart for y_t mod 2^m; enumerate the chart on residues 0 through 2^m−1. Preserve those m bits as a lookahead queue. To screen x+y_t, also keep x mod 2^m. Initially y_9 is y_9(507)+729u, so the initial queue specifies u mod 2^(m−9) when m≥9, and hence x mod 2^m. No next-step independence is imposed on the two observed chords: shifting preserves their overlapping queue and appends only one genuinely free bit. On the first eligible t=14,...,72 with a square residue, absorb the phase. After time 72 charge all remaining phases surviving to 73, without testing any future chords; no later event can occur before the first drop on a phase already eliminated by it. This last term is under 0.000000174, normalized to the initial progression. The old 73-and-later cutoff alone was about 0.002554; the difference is accounted for by phases already absorbed, not by a new reverse estimate.

By CRT the finite dyadic cylinder proportions are exact natural densities on the full integer progression. For the finitely many inspected prefixes a below-one affine slope permits surviving carries only for finitely many low x. Neither comparison asserts a density among Pell-restricted seeds or proves integrality of a chord. For actual integer squares, any fixed finite band has relative density zero (each fixed prefix gives an affine function on a progression); the value above is the stronger **usable dyadic filter** for enqueueing reverse searches on individual phases, not a claimed positive density of square chords. Contrast the [first-nine square-chord ternary bound](https://github.com/eliottcassidy2000/math/blob/60b9d5a422743f59039b2f4b21bdcb0bd170c969/research/collatz-missed-phase-square-chord-first-nine-joint-under-four-per-thousand.md): the filters address different sides of the same named seed, and neither guarantees a reverse path.

```js
function calc(from,to,m=9){
 const W=1<<m, mask=W-1,g=Array(W).fill(-1), squares=new Set(Array.from({length:W},(_,i)=>i*i%W));const T=y=>y%2?(3*y+1)/2:y/2;
 for(let y=0;y<W;y++){let z=y,w=0;for(let j=0;j<m;j++){w=2*w+z%2;z=T(z);}if(g[w]!==-1)throw Error("parities");g[w]=y;}
 const phaseSpan=1<<Math.max(0,m-9),inv=Array(phaseSpan);let y0=507;for(let i=0;i<9;i++)y0=T(y0);for(let u=0;u<phaseSpan;u++)inv[(y0+729*u)%phaseSpan]=u;let z=new Map(Array.from({length:W},(_,w)=>[W*(512*inv[g[w]%phaseSpan]+13)+w,1n]));
 let accum=0n;const entries=[];
 for(let t=9;t<=to;t++){const wnext=new Map(), d=1n<<BigInt(t);let h=0n;
  for(const [key,c] of z){const w=key&mask,s=key>>m,phase=s>>9,k=(s&511)>>1,oddtrail=s&1;
   if(!oddtrail&&t>=from&&squares.has((g[w]+507+512*phase)%W)){h+=c;continue;}
   for(let j=0;j<2;j++){const cur=w>>(m-1),nk=k+cur,nt=cur?0:1-oddtrail;if(3n**BigInt(nk)<=2n*d)continue;
    const K=W*(512*phase+2*nk+nt)+((2*w+j)&mask);wnext.set(K,(wnext.get(K)??0n)+c);}
  }
  accum=2n*accum+h*2n;entries.push([t,h,accum]);z=wnext;
 }
 const tail=[...z.values()].reduce((a,b)=>a+b,0n),den=1n<<BigInt(to-8+m);
 return {entries,tail,den,accum};
}

const r=calc(14,72,12);
if(r.accum+r.tail!==7736269065238736101184n||r.den!==(1n<<76n))throw Error("marked cover");
```
