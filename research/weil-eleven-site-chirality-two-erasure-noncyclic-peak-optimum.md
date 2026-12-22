# Eleven-site chirality: exact two-erasure peak with a noncyclic whole-output bank

22 Dec 2026. [Shannon's monomial spinor load census](https://github.com/eliottcassidy2000/math/blob/b1fbb2d013c4b7b28858d5518d9bf80bac3a1289/research/shannon-wilson-bouquet-joint-read-leaf-optimum-monomial-mds.md) gives 16 output groups for eleven imaginary slots: 8×2,9×1,10×8,12×5 named triple leaves, total 165. Heraclitus, Euler and Riemann optimize cyclic or tree recoding; here take t=2E+F=2 (one false or two erased reads). Require minimum 18 reports and minimum 495 private triangle leaves, with whole-output groups, i.e. every occurrence of an output includes all its leaves. Each output coordinate appears exactly three times. Every 16-row encoding minor must be nonsingular, a sufficient condition for robust recovery even on arbitrary aggregate output vectors.

**Theorem:** minimum peak is exactly 30 leaves = 61 physical vertices per read within this architecture. Cyclic length-three output windows alone require 31 leaves = 63 vertices. Thus even at optimal read and total leaf counts, noncyclic support geometry has a strict peak advantage, unlike the one-erasure tree theorem. This is not a lower bound for split-triple banks or factorized three-hub networks.

## Lower bound before any coefficient algebra

Let C be the integer leaf cap. Suppose C≤29. Each row contains at most three groups since min load 8. Let d_i be its group count. All 16 groups have exactly three appearances, so Σd_i=48, Σ(3−d_i)=54−48=6. The unused capacity at cap 29 is at least 5(3−d_i): for d_i=2 the row weighs at most 24, for d_i=1 at most 12, for d_i=0 zero, and for d_i=3 the assumed cap suffices. Therefore total unused capacity is at least 30. But total unused capacity is exactly 18·29−495=27, contradiction. This rules out all recoding geometries at 29 or less, not just MDS ones.

More generally for n rows, group weights between u,v, cap C, total group incidence M and total weight W, put d=floor(C/u). Necessarily dn≥M, and
    nC−W ≥ (dn−M) min_(0≤j<d) max(0,C−jv)/(d−j).
This is an extra peak-cap sieve beyond the average and each individual weight.

## Upper bound: explicit noncyclic support and integer full-spark bank

Index rows 0,...,17 and output groups in the weight order
    w=[8,8,9,10,10,10,10,10,10,10,10,12,12,12,12,12].
Each column uses the three rows listed below, with the corresponding positive integer coefficients (not normalized; private-leaf compiler scales them as needed).

    rows = [[12,3,8],[6,11,10],[9,11,7],[7,14,4],[4,12,5],[3,6,14],[5,13,10],[5,13,8],[7,14,1],[4,12,9],[9,13,2],[16,11,15],[17,0,2],[16,17,6],[0,10,15],[8,1,3]]
    coefficients = [[245,828,464],[300,720,336],[677,217,158],[563,515,383],[223,67,896],[442,314,575],[464,726,276],[111,801,470],[9,783,174],[658,223,633],[336,665,754],[692,753,315],[173,148,253],[57,684,211],[110,280,352],[151,851,46]]

Row loads are [24,22,22,30,30,30,30,29,30,29,30,29,28,30,30,24,24,24]. Sum 495, maximum 30. Every pair of deleted rows leaves a 16×16 determinant nonzero modulo the prime 1009: 153 exact checks, nonzero residues have minimum 10 and sum 68018 (canonical residues 0,...,1008). Hence every survivor minor is also nonzero over Q. The integer coefficients exhibit a real full-spark bank without any appeal to genericity. As in Shannon's compiler, each named triple appears exactly three times. It retains the optimal total graph cost 18+2·495=1008 vertices across reads.

## Why cyclic windows are strictly worse

The cyclic format places 16 loads and two zero placeholders around an 18-cycle, giving each row the sum of its three consecutive placement loads. A complete finite multiset search fixing one zero by rotation ruled out cap 30 in 150,553 recursive states. At cap 31, the cyclic placement
    [0,10,10,10,10,10,8,10,12,8,10,12,9,10,12,0,12,12]
works. Hall expansion for cyclic intervals is already proved in [Riemann's construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797953723108099?thread_ts=1797701344.952619). The lower bound on cyclic cap 30 uses exact search, reproduced below (no floating point).

```js
const w=[8,8,9,10,10,10,10,10,10,10,10,12,12,12,12,12];
const rows=[[12,3,8],[6,11,10],[9,11,7],[7,14,4],[4,12,5],[3,6,14],[5,13,10],[5,13,8],[7,14,1],[4,12,9],[9,13,2],[16,11,15],[17,0,2],[16,17,6],[0,10,15],[8,1,3]], coeff=[[245,828,464],[300,720,336],[677,217,158],[563,515,383],[223,67,896],[442,314,575],[464,726,276],[111,801,470],[9,783,174],[658,223,633],[336,665,754],[692,753,315],[173,148,253],[57,684,211],[110,280,352],[151,851,46]];
const q=16,n=18,p=1009;
const load=Array(n).fill(0), M=Array.from({length:n},()=>Array(q).fill(0));
for(let j=0;j<q;j++)for(let k=0;k<3;k++){let i=rows[j][k];load[i]+=w[j];M[i][j]=coeff[j][k];}
if(Math.max(...load)!==30||load.reduce((a,b)=>a+b,0)!==495)throw Error("load");
const inv=Array(p).fill(0);inv[1]=1;
for(let i=2;i<p;i++)inv[i]=(p-Math.floor(p/i)*inv[p%i]%p)%p;
function det(A){A=A.map(r=>r.slice());let d=1;
 for(let i=0;i<q;i++){let j=i;while(j<q&&!A[j][i])j++;if(j===q)return 0;
  if(j!==i){[A[i],A[j]]=[A[j],A[i]];d=(p-d)%p}
  let a=A[i][i];d=d*a%p;let f=inv[a];
  for(let k=i+1;k<q;k++){let b=A[k][i]*f%p;for(let l=i;l<q;l++)A[k][l]=(A[k][l]-b*A[i][l]%p+p)%p}
 }return d}
let ds=[];for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)ds.push(det(M.filter((_,i)=>i!==x&&i!==y)));
if(ds.length!==153||!ds.every(Boolean)||Math.min(...ds)!==10||ds.reduce((a,b)=>a+b,0)!==68018)throw Error("minor");
const vals=[0,8,9,10,12],cnt=[1,2,1,8,5],a=[0];let nodes=0;
function search(){nodes++;if(a.length===18)return a[16]+a[17]+a[0]<=30&&a[17]+a[0]+a[1]<=30;
 for(let j=0;j<5;j++)if(cnt[j]&&(a.length<2||a.at(-1)+a.at(-2)+vals[j]<=30)){
 cnt[j]--;a.push(vals[j]);if(search())return true;a.pop();cnt[j]++}
 return false;}
if(search()||nodes!==150553)throw Error("cyclic");
```

## Archival connections

* [Two oblivious circular erasures, Hall-optimal wide windows](https://github.com/eliottcassidy2000/math/blob/4dd7fe3fc62d08844cefa1560ab1ba9e75812720/research/heraclitus-circular-wide-window-two-oblivious-erasures-Hall-optimum.md): expansion/matching protects against physical erased names; the new noncyclic support explicitly verifies every two-name deletion.
* [Frozen cofactor hypergraphs with a distinct odd prime per edge](https://github.com/eliottcassidy2000/math/blob/4dd7fe3fc62d08844cefa1560ab1ba9e75812720/research/frozen-cofactor-hypergraphs-one-odd-prime-per-edge.md): named incidence supports can be certified by finite-field determinants rather than scalar counts. Here 1009 simultaneously certifies all survivor minors, rather than acting as one prime per edge.
* [Gilbreath pooled-read peak gap load](https://github.com/eliottcassidy2000/math/blob/4dd7fe3fc62d08844cefa1560ab1ba9e75812720/research/heraclitus-gilbreath-pooled-read-peak-gap-load.md): peak and aggregate physical resource need separate ledgers; here the optimal aggregate is fixed, and noncyclic incidence lowers only the peak.

This advances the finite noncommuting determinant compiler and resource dictionary, not an unrestricted determinant-inversion or global shtuka theorem.
