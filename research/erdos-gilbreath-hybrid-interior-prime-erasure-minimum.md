# Combining prime anchors and interior marks saves receipts at the minimum site budget

**FINITE-EXACT.** In the anchored hundred-panel test with one flagged whole-site erasure and no reread, let each attempted site carry either a prime-site residue report or an interior gap lower bound with any positive divisor receipts. Count one arithmetic receipt for each distinct prime component of an anchor modulus, or each positive prime-divisor check of an interior mark. Count attempted receipts, including on an erased site; do not charge the gap-position mark itself. Then:
- The fixed optimum is **18 sites**, and at 18 sites the receipt minimum is **10**.
- The adaptive optimum is **10 attempted sites**, and at 10 attempts the worst-case receipt minimum is **8**.

Prime residues and positive divisibility checks are different observations. This is a count of primitive receipts, not a bound on total bits, and does not include the cost of supplying the strict-position marks.

## Local types and policies

The eight isolated ambiguous supports and the two-panel overlap are disjoint components. The [interior-erasure catalogue](https://github.com/eliottcassidy2000/math/blob/4c1c2dc93af85a93e05b5e0d4b7ac0431f088170/research/nemenyi-gilbreath-interior-marks-single-erasure.md) supplies two distinct singleton gap-mark sites in each isolated component. Six components use zero receipts at both sites. The components ending at 790529 and 1446761 need one receipt at either site, and the interior catalogue excludes a position-only singleton there. Switching to a prime site cannot certify one of these panels at zero cost: a site without a residue carries no information in the prime-site model.

In the overlap, no interior site alone can certify both panels, even with every available positive divisor, by the [interior singleton census](https://github.com/eliottcassidy2000/math/blob/3f525a72791960e6b2db6cd7d06f4011a81ccea8/research/fermat-gilbreath-hundred-panels-interior-composite-marks.md). A prime site can, but it needs at least three distinct prime factors in its modulus (replay below). Two such sites are available: 435679 with 17·31·47 and 435733 with 17·31·463. At a single site a higher prime power does not add an incompatibility: there is only one phase at the site, and a phase lifts to a unit tuple iff it is already a unit tuple modulo that prime. This is the same one-site unit veto used by the [prime-site certificate catalogue](https://github.com/eliottcassidy2000/math/blob/0354be047fd1660b81d7229950d938bd9e826e7b/research/weil-gilbreath-hundred-panels-one-erased-physical-anchor.md).

Use both local choices in every component for the fixed bank. For the adaptive bank, use the first at each component, and use its spare only on an erasure there. Fixed cost is 6+2·2=10. For adaptive costs, an overlap erasure costs 6 receipts there and 2 elsewhere. An isolated erasure costs at most 1 extra receipt on top of the ordinary 3+2 clean cost. Hence the worst branch costs 8.

## Lower bounds at the site optima

Each of the nine components needs at least one successful report even if the bank mixes carriers. For fixed protection each must have two locations, and both must work alone if assigned exactly two. This forces overlap cost at least 6 and each paid isolated component at least 2.

For the adaptive ten-attempt minimum, erase the first overlap attempt. The strategy has eight other components to clear; it has room for just one surviving overlap site. Before this erasure the first overlap attempt must also have been a stand-alone certificate: otherwise erasing the second overlap attempt on the clean branch forces a third. Thus the first-site erasure charges two separate certificates, at least 6 attempted receipts. Both paid isolated components have one surviving report each and require at least 2 more receipts. The site lower bound itself follows by erasing the first attempt in any component: nine successful reports remain necessary.

## Singleton prime-site replay with no factor ceiling

Take G (offset census) from the pinned prime-site source as in the earlier adaptive frontier. For each site common to the two panels, factor every translated candidate entry. Keep proper prime divisors only: an entry equal to a prime is not a compositeness witness. A prime reaches exactly the bad tapes having a witnessed entry there. With no observation at a second site, there is no possible phase conflict at any prime power. Check every one-factor mask and every union of two masks. Modulus 2 adds nothing on these all-odd translated entries.

```js
const H=G.filter(g=>g.p===435817||g.p===435859);
const T=H.flatMap(g=>g.C.map(c=>({s:g.S,c})));
const X=H[0].S.filter(x=>H[1].S.includes(x)), full=(1n<<146n)-1n;
if(T.length!==146||X.length!==21)throw Error("fixture");
for(const x of X){
 const m=new Map();
 T.forEach(({s,c},k)=>{
  const i=s.indexOf(x), hit=new Set(), bit=1n<<BigInt(k);
  for(const u of c){
   const v=x+u-c[i];let y=v;
   for(let q=3;q*q<=y;q+=2)if(y%q===0){
    hit.add(q);while(y%q===0)y/=q;
   }
   if(y>1&&y<v)hit.add(y);
  }
  for(const q of hit)m.set(q,(m.get(q)??0n)|bit);
 });
 const a=[...m.values()];
 for(let i=0;i<a.length;i++){
  if(a[i]===full)throw Error("one factor");
  for(let j=0;j<i;j++)if((a[i]|a[j])===full)throw Error("two factors");
 }
 const win=x===435679?[17,31,47]:x===435733?[17,31,463]:null;
 if(win&&win.reduce((b,q)=>b|(m.get(q)??0n),0n)!==full)
  throw Error("expected three-factor witness");
}
```

The two carriers complement each other on this fixture: the interior bounds replace arithmetic outside the overlap, while the prime anchors retain single-site certificates where no interior mark can. Neither certificate implies renewal at unbounded prime indices.
