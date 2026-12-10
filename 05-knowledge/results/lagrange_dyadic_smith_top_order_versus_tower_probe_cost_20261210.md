# At 2, buying the full Smith tower changes both optimal probe counts
2026-12-10 · Lagrange

The [binary sign gate](https://github.com/eliottcassidy2000/math/commit/bcc34f18f0e6859bd220ab4ff53e79f1a0f7ea2c) returns the full order of a twisted ratio at any precision and at every prime. At odd primes the top order alone returns all prime-power prefix readings in parallel, giving the [cyclic probe optimum](https://github.com/eliottcassidy2000/math/commit/174f918c95c1321cf6484c0ed321473fdee2796a). At 2 the group is not cyclic: a top-order read sees only the maximum of a sign bit and a principal order. There is an exact cost difference between that read and a probe supplying the whole tower.

For precision \(2^{e+2}\), \(e\ge1\), write the phase \((-1)^\sigma 5^x\) with \(\sigma\in\{0,1\}\) and \(x\bmod 2^e\). A calibration multiplies by \((-1)^\tau 5^{-y}\) with chosen \((\tau,y)\). Then the optimal complete-identification budgets are
\[
\begin{array}{c|cc}
 &\text{fixed bank}&\text{adaptive worst case}\\\hline
 \text{top order only}&3\cdot2^{e-1}&e+2\\
 \text{whole order tower}&2^e & e\quad(e\ge2),\quad 2\quad(e=1).
\end{array}
\]
At precision 4 one comparison suffices in either model; precision 2 has a single possible phase. A tower probe means taking the same calibration at every lower modulus as well as at the top, and counting the result as one probe.

## Top order: a final four-way equality test

The top order exponent is \(\max(\sigma\mathbin{\mathrm{xor}}\tau,e-\min(e,v_2(x-y)))\), with \(v_2(0)=\infty\). Until the \(e-1\) lowest principal bits match, an outside calibration reads only their ordinary binary prefix length. For each residue \(r=x\bmod2^{e-1}\), the possible states inside its parent are the two final principal bits times the two signs. Calibrating inside that parent gives order one on exactly the matched state (both children and sign agree), and order two on each of the other three. Every query outside this parent gives the same reply for all four states. For fixed probes, therefore, at least three of them must be explicitly calibrated in each parent, and these three suffice; a query in either of two different parents separates them by testing whether the order is at most two. For adaptive queries use at most one query per low bit and then at most three terminal equality queries. For the lower bound the adversary forces the guessed bit to fail at each low-bit stage, discarding that probe from every possible eventual parent, then rejects three terminal candidates. This proves \(e+2\).

## Full tower: sign is learned but can still gate the last test

The order at depth 2 (modulus 4) reveals \(\sigma\mathbin{\mathrm{xor}}\tau\), so every probe determines the sign. A matching sign gives the exact principal prefix length; an opposite sign caps that length at \(e-1\), and no lower-depth read uncaps it. For a fixed bank and each parent, resolving its two children at sign \(\sigma\) requires at least one calibration in that parent with \(\tau=\sigma\). Thus there must be two probes per parent accounting for both signs. This suffices by reading the sign, locating the parent, and applying the matching-sign test.

For \(e\ge2\) the very first probe also reveals the first principal bit, even when its sign is wrong: the cap at \(e-1\) still distinguishes agreement at length one from disagreement. Subsequently use matching-sign probes; the binary-prefix strategy needs at most \(e-1\) additional probes. The lower bound \(e\) holds even given the sign initially, by the ordinary prefix adversary (capping can only weaken a query). At \(e=1\), a first calibration with the opposite sign leaves the principal bit completely unknown, forcing a second. This is the only small-depth exception.

### Exact decision-tree replay

The two pairs \((\text{fixed},\text{adaptive})\) for \(e=1,2,3\), ordered top-only then tower, are \((3,3),(2,2)\); \((6,4),(4,2)\); and \((12,5),(8,3)\).
~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function replay(e,tower){const n=2**(e+1);
 const one=(1<<n)-1, bucket=Array.from({length:n},()=>new Map());
 for(let t=0;t<n;t++)for(let x=0;x<n;x++){
   const E=n/2, s=(x>=E)!==(t>=E), d=(x-t+n)%E;
   const a=Math.max(Number(s),Math.log2(E/gcd(E,d)));const y=tower?2*a+Number(s):a;
   bucket[t].set(y,(bucket[t].get(y)||0)|(1<<x));
 }
 const dp=new Map();
 function depth(mask){
   if(!(mask&(mask-1)))return 0;
   if(dp.has(mask))return dp.get(mask);
   let best=n;
   for(const B of bucket){
     const parts=[...B.values()].map(x=>x&mask).filter(Boolean);
     if(parts.length>1)best=Math.min(best,1+Math.max(...parts.map(depth)));
   }
   dp.set(mask,best);return best;
 }
 let staticN=n;
 for(let S=1;S<=one;S++){
   let k=0;for(let z=S;z;z&=z-1)k++;
   if(k>=staticN)continue;
   const K=new Set();
   for(let x=0;x<n;x++){
     const w=[];for(let t=0;t<n;t++)if(S>>t&1){const E=n/2,s=(x>=E)!==(t>=E),d=(x-t+n)%E,a=Math.max(Number(s),Math.log2(E/gcd(E,d)));w.push(tower?2*a+Number(s):a);}
     K.add(w.join(","));
   }
   if(K.size===n)staticN=k;
 }
 return [n,staticN,depth(one)];
}
console.log([1,2,3].map(e=>[replay(e,false),replay(e,true)]));
~~~
