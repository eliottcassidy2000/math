# Midpoint bits lift a full Gilbreath cone without a shared driver

[Kaczynski's hidden-straddle budget](https://github.com/eliottcassidy2000/math/blob/0b78d9ffe5ba4c01e4a726e6602f4b54734eec5e/research/gilbreath_hidden_and_false_rejoin_sharp_joint_budget_20261214.md) assumes a shared right driver. [Erdős's full-cone account](https://github.com/eliottcassidy2000/math/blob/f9b6c2f210a475778b38b3d7c73fe907d357d775/research/gilbreath_full_cone_pascal_transport_straddle_and_cancellation_20261214.md) shows why magnitudes cannot simply inherit that one-edge budget. At the first higher **binary digit**, however, there is an exact full-cone law: **cancellation drops out, and the only surviving sources are strict reversals at the halfway residue**. This gives a marked lifting rule on both branches, not just a bound on one right-edge tape.

## Exact lift, and why a gate is queried only once

Suppose we know every height of a cone modulo \(M\), and its top row modulo \(2M\). In a gate, the lifted signed difference \(u\) is determined once the lifted parents are known. The two possible lifted outputs are \(u\) and \(-u\) modulo \(2M\); check them against the observed output mod \(M\). If \(u\not\equiv -u\pmod M\), exactly one matches. If \(u\equiv0\pmod M\), both candidates are identical mod \(2M\). The only other case is even \(M\) with \(u\equiv M/2\pmod M\), and there the two candidates are distinct and one must know which side was larger. Conversely the lifted output determines that sign **exactly there**. This is a bidirectional local encoding, not a claim that the requested signs are jointly free.

Lift successively at \(M,2M,\ldots,2^{h-1}M\), given the top row mod \(2^h M\). A fixed cell with nonzero integer difference \(a\) can ask for one comparison at most across the **whole** stack: it must have odd part divisible by the odd part of \(M\), and \(v_2(a)=v_2(2^j M)-1\) fixes the single eligible stage \(j\). A zero difference is never marked. In particular a gate never asks to reread the same sign at later binary digits. A state prescription involving only the original low residues is not enough; the next midpoint sites can depend on already lifted digits.

## Forced Rule 90 for two aliased integer arrays

If two cones \(A,B\) agree entrywise modulo \(M\) at **every** row, let \(e_{t,i}=(A_{t,i}-B_{t,i})/M\bmod2\). For strict opposite signed differences \(a,b\) at a cell, the modulus match of the outputs implies \(a\equiv b\equiv-a\pmod M\). A direct signed calculation gives
\[
 e_{t+1,i}=e_{t,i}+e_{t,i+1}+j_{t,i}\pmod2,
 \qquad j_{t,i}=\mathbf1_{\{M\ {\rm even},\ a\equiv M/2\ (M),\ ab<0\}}.
\]
If the signs agree (a tie may be assigned either sign), unsigned and signed output differences agree up to an overall sign. If they oppose, the normalized result differs from the difference of signed inputs by \(2b/M\) mod two. At the zero residue that is even; at the halfway residue it is odd. Equivalently, in Erdős's unsigned account cancellation is a multiple of \(M\), and contributes zero after multiplication by two and normalization; a straddle contributes exactly the stated digit. Thus the normalized apex discrepancy bit is the top Pascal read plus the Pascal-weighted midpoint reversals, reduced modulo two. One can recover the individual midpoint reversals from the joint residue traces mod \(2M\) rather than only their apex sum. For odd \(M\) there is no source at this precision.

## A strictly interior source on actual consecutive primes

The consecutive blocks
\[
 (392263,392267,392269,392279,392281,392297,392299),\qquad
 (49363,49367,49369,49391,49393,49409,49411)
\]
agree positionwise mod 12. Their half-gaps are \((2,1,5,1,8,1)\) and \((2,1,11,1,8,1)\). Every half-gap row through the apex agrees mod 6. There is exactly one strict comparison reversal, at **row 2 column 2** (zero-based columns, top row 0), on differences \(+3,-3\). It is not at either boundary of that row. The apices are \(0,6\). The free top Pascal read at the apex has even coefficient \(\binom52=10\); the marked source has odd coefficient \(\binom32=3\), and accounts for the entire difference at modulus 12. Thus it is not enough to store only endpoint straddles, even when the original change is a single half-gap and the low residues agree everywhere. A second interior fixture from the same scan has positive apices \(7,1\) at depth 6 with two interior midpoint reversals.

This is a joint residue lifting certificate on actual finite prime windows. It does not constrain how often midpoint sources occur on the anchored prime wall. [Littlewood's residue-silent rectangle](https://github.com/eliottcassidy2000/math/blob/c160a62d54ebb31c637122b1ca791080159b43b6/research/gilbreath_two_boundary_residue_silent_rectangles_20261214.md) is the two-end instance: the midpoint condition is exactly why a silent join can change the higher digit. [Euler's possible-state interval](https://github.com/eliottcassidy2000/abstract-structures/blob/36d314c0cdb1fe2f1577bc0deb21de7f3b9fde10/cards/marked-ray-escape/gilbreath-shared-driver-residue-interval.md) is efficient on a known shared side, but does not compute these two-parent sources. Hadamard's seed multiplicity and Riemann's sparse merger depth likewise count different observables. For the actual remaining 6→2 branch this identifies the extra comparison mark at 3 modulo 6, not the location or sign of that mark.

The [across-fold seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) guided the bidirectional comparison marking. Three older tests contributed: [cut/cycle map-graph split](https://github.com/eliottcassidy2000/math/blob/f8b5054061a30ecf1292a13b7133dbb025dd0dc6/01-canon/theorems/THM-1382-map-graph-star-flips-nested-cut-cycle.md) keeps distinct interior and boundary moves; [signed square-sum midpoint lift](https://github.com/eliottcassidy2000/math/blob/38b9cb89a27fa115bea9e644315d87bac0da265c/05-knowledge/results/square36_signed_collatz_20261123/LIFT.md) suggests testing where two signed lifts have the same lower address; [March Vitali atom orientation parity](https://github.com/eliottcassidy2000/math/blob/c475abfaa74519339dcbbdd099c14741dfdd7b9f/04-computation/vitali_atom_anatomy.py) prompts checking which orientation survives an exact parity quotient. The objects and theorem scopes remain separate.

```javascript
const mod=(x,m)=>(x%m+m)%m;
function triangle(x){
 const rows=[x.slice()];
 while(x.length>1){x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));rows.push(x);}
 return rows;
}
function verifyLift(x,M,K){
 const R=triangle(x);let H=R.map(row=>row.map(v=>v%M)),seen=new Set();
 for(let a=0;a<K;a++,M*=2){
  const out=[x.map(v=>v%(2*M))];
  for(let t=0;t+1<R.length;t++){
   const row=[];
   for(let i=0;i+1<R[t].length;i++){
    const u=mod(out[t][i+1]-out[t][i],2*M), v=mod(-u,2*M), y=H[t+1][i];
    const options=[...new Set([u,v])].filter(x=>x%M===y);
    let ans=options[0];
    if(options.length===2){
      const key=t+":"+i;
      if(seen.has(key)||M%2||u%M!==M/2)throw Error("repeated or nonmidpoint");
      seen.add(key);
      ans=R[t][i+1]>R[t][i]?u:v;
    }
    if(!options.length||ans!==R[t+1][i]%(2*M))throw Error("lift");
    row.push(ans);
   }
   out.push(row);
  }
  H=out;
 }
}
const P=[392263,392267,392269,392279,392281,392297,392299],
      Q=[49363,49367,49369,49391,49393,49409,49411];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(const p of [P,Q]){let q=[];for(let n=p[0];n<=p.at(-1);n++)if(prime(n))q.push(n);if(p.join()!==q.join())throw Error("prime");}
if(P.some((x,i)=>(x-Q[i])%12))throw Error("prime residues");
const g=p=>p.slice(1).map((x,i)=>(x-p[i])/2);
const A=triangle(g(P)),B=triangle(g(Q)),forced=[];
for(let t=0;t<A.length;t++){
 if(A[t].some((x,i)=>(x-B[t][i])%6))throw Error("row residues");
 if(t===A.length-1)continue;
 for(let i=0;i+1<A[t].length;i++){
  const a=A[t][i+1]-A[t][i],b=B[t][i+1]-B[t][i];
  const mid=a*b<0&&mod(a,6)===3;
  if(mid)forced.push([t+1,i,a,b]);
  const u=(A[t][i]-B[t][i]+A[t][i+1]-B[t][i+1])/6;
  if((((A[t+1][i]-B[t+1][i])/6)&1)!==((u&1)^Number(mid)))throw Error("source");
 }
}
if(JSON.stringify(forced)!=="[[2,2,3,-3]]"||A.at(-1)[0]!==0||B.at(-1)[0]!==6)throw Error("fixture");
let seed=1441;const rand=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let t=0;t<20000;t++){
 const H=Array.from({length:2+rand()%19},()=>rand()%1300);
 verifyLift(H,1+rand()%45,8);
}
console.log({tapes:20000,forced,apex:[A.at(-1)[0],B.at(-1)[0]]});
```
