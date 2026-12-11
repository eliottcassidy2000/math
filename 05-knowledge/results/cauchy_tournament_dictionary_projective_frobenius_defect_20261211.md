# Tournament dictionary: from a Frobenius cycle to a metagraph edit cost

December 11, 2026 · Cauchy. Group theory, elliptic curves, modular forms and discrete dynamics need not share an invariant to share a useful construction. Here the transfer is exact: a projective torsion action determines the complete distribution of labelled tournament edit defects when its determinant character specifies preserve versus reverse. It also gives a small ordinary [A000568](https://oeis.org/A000568/internal) census after forgetting the mark. This is not an alternative proof of BSD.

## 1. Orbit signs determine a whole defect enumerator

Use the Hamming cube of orientations of the unordered pairs on a named vertex set. Its quotient by relabeling is the single-arc-reversal tournament metagraph on A000568 classes; that is not the blue/black path-complement incidence graph. Fix a permutation \(g\) of the vertices and a sign \(\epsilon\in\{+1,-1\}\), writing \(\epsilon T\) for \(T\) or its converse. Define the **marked** defect
\[
                              d_g(T)=d_{\mathrm{Ham}}(gT,\epsilon T).
\]
On an orbit \(O\) of unordered pairs of length \(m\), iterating \(g\) around the orbit either preserves or interchanges the two endpoints. Let its sign be \(\eta_O=+1\) or \(-1\) accordingly. The number of bad edge constraints on that cycle has parity determined by \(\tau_O=\epsilon^m\eta_O\): even for \(+1\), odd for \(-1\). Conversely any bad-edge subset with that parity has exactly two assignments of orientations: start with either bit and propagate around the orbit. Therefore
\[
            \sum_T z^{d_g(T)}=\prod_O\big((1+z)^{|O|}
                                              +\tau_O(1-z)^{|O|}\big).        \tag{1}
\]
In particular the minimum defect is the number of negative \(\tau_O\) and the minimizing tournaments number \(2^{\#O}\prod_{\tau_O=-1}|O|\). At zero defect the marked tournaments form a cube: flip an entire orbit to change a coordinate, with labelled distance the weighted Hamming distance using weights \(|O|\). Projection to the unmarked metagraph can collapse or shortcut it. In particular (1) is not the distribution of distance between unmarked classes: for \(\epsilon=+1\), \([gT]=[T]\) always.

Another formulation makes the group-theoretic scope clear. Given a group \(G\) on the vertices and a sign character \(\chi:G\to\{\pm1\}\), a simultaneous signed orientation exists exactly when \(\chi\) restricted to the stabilizer of each unordered pair agrees with the action on its two endpoints. In that case there are exactly \(2^{\#(\binom V2/G)}\) orientations: choose one ordered direction per pair orbit and extend by the character. Existence for one Frobenius generator is not simultaneous existence for every element of a Galois image.

## 2. Read the projective torsion action

Let \(E/\mathbb Q\) be an elliptic curve and \(\ell\) odd. Its projective torsion chart is \(\mathbb P(E[\ell])\cong\mathbb P^1(\mathbb F_\ell)\). At good \(p\ne\ell\), use \(g=\overline{\rho_{E,\ell}(\mathrm{Frob}_p)}\) and \(\epsilon=\chi_\ell(\det g)=\chi_\ell(p)\). The sign is well-defined projectively. It is the same determinant character seen on cross-lines of the [doubled torsion chart](https://github.com/eliottcassidy2000/math/commit/099148072ab644e4d1965ea2f93ea809fea5c964), but we ask whether one can put an ordinary tournament on the projective lines themselves with this action. We do not retain the sheet bit that would recover the trace sign or the Euler factor.

Write \(d\) for projective order. The split row has two fixed lines and \(k=(\ell-1)/d\) cycles of length \(d\); the nonsplit row has \(k=(\ell+1)/d\) cycles of length \(d\) and no fixed lines. These are the multiplication actions of the split and nonsplit Cartans, of orders \(\ell-1\) and \(\ell+1\); in the latter identify lines with \(\mathbb F_{\ell^2}^\times/\mathbb F_\ell^\times\). The nonscalar unipotent row has one fixed line and one \(\ell\)-cycle, with determinant square. In either Cartan, a nonsquare-determinant element has the full 2-part of the Cartan order in its order \(d\). In the split Cartan this is the square-class character of the diagonal ratio; in the nonsplit Cartan it is the norm square-class character, nontrivial on a generator.

In particular all the defects are explicit:

| Projective type | Sign | Minimum marked defect |
|---|---:|---:|
| identity, unipotent, or any odd order | \(+\) | \(0\) |
| split or nonsplit, even \(d\) | \(+\) | \(k\) |
| split, even \(d\) | \(-\) | \(1+k\,1_{4\mid d}\) |
| nonsplit, even \(d\) | \(-\) | \(k\,1_{4\mid d}\) |

Indeed between two length-\(d\) cycles there are \(d\) orbits of length \(d\), none swapping the endpoints; a fixed-to-moving pair similarly runs for length \(d\). Inside an even cycle only the antipodal pair orbit swaps its endpoints, at length \(d/2\). Two fixed lines have a singleton pair orbit, which is frustrated when \(\epsilon=-1\). Combined with (1), the table determines not just the answer yes or no but the cost distribution and number of optimal decorations for each Frobenius type.

**Dynamics.** Retest after a residue field extension of degree \(j\), so the marked action is \(g^j\) and the sign becomes \(\epsilon^j\). The smallest such degree for a zero-defect decoration is \(2^{v_2(d)}\), except for an already admissible nonsplit negative element with \(v_2(d)=1\), where it is one. If the starting sign is positive, an even-order power cannot preserve any tournament. If negative, an odd power retains the same obstruction: it retains both the 2-part of \(d\) and the split/nonsplit type. An even power becomes positive and then has to kill the full 2-part. This is a minimum **over decorations**, not a fixed decoration's field of definition.

## 3. Prime densities for full projective image

Suppose the mod-\(\ell\) image is projectively full (in particular this holds for all sufficiently large \(\ell\) of a fixed non-CM curve by Serre's theorem; see [Zywina](https://arxiv.org/abs/1508.07661)). Chebotarev gives, among good primes, density
\[
        \frac1{2\cdot 2^{v_2(\ell-1)}}+\frac1{2\cdot 2^{v_2(\ell+1)}}
\]
admitting a preserving decoration. The density admitting a reversing decoration **with the determinant sign** is \(1/4\) if \(\ell\equiv1\bmod4\), and zero if \(\ell\equiv3\bmod4\).

To count, let \(a,b\) be the odd parts of \(\ell-1,\ell+1\). The split tori correspond to unordered pairs of rational lines and number \(\ell(\ell+1)/2\). The nonsplit tori correspond to conjugate pairs of nonrational lines in \(\mathbb P^1(\mathbb F_{\ell^2})\) and number \(\ell(\ell-1)/2\). Each nonidentity semisimple element belongs to the unique such torus determined by its eigenline pair and by fixing the lines individually. Including identity and the \(\ell^2-1\) nontrivial unipotents, the count of odd-order elements is
\[
 \ell^2+\ell(\ell+1)(a-1)/2+\ell(\ell-1)(b-1)/2.
\]
Divide by \(\ell(\ell-1)(\ell+1)\). Only nonsplit negative elements with \(v_2(d)=1\) reverse at zero cost. That requires \(\ell+1\equiv2\bmod4\), and then each nonsplit torus contributes exactly \(b\) elements. These are counts of conjugacy-invariant conditions, so [Chebotarev](https://arxiv.org/abs/2103.14747) applies. For a smaller projective image use the same pointwise tests but count in that image, not in the full group.

## 4. Six vertices: how much the A000568 quotient forgets

For \(\ell=5\) one gets 45 preserving and 30 reversing elements out of 120. The following is a finite census on the 56 ordinary tournament classes of order 6. For each projective cycle/sign type it counts minimizers for a fixed labelled representative, then collapses them under **all** vertex relabelings. The last column does not count equivalent marked pairs. Types can overlap on the same ordinary classes, so the column is not a partition of A000568(6).

| Cycle type on the six lines | Sign | Minimum | Labelled minimizers | Distinct ordinary classes |
|---|---:|---:|---:|---:|
| \(1^6\) | \(+\) | 0 | 32768 | 56 |
| \(1,5\) | \(+\) | 0 | 8 | 2 |
| \(1,1,2,2\) | \(+\) | 2 | 512 | 21 |
| \(1,1,4\) | \(-\) | 2 | 64 | 4 |
| \(2,2,2\) | \(-\) | 0 | 512 | 12 |
| \(3,3\) | \(+\) | 0 | 32 | 3 |
| \(6\) | \(-\) | 0 | 8 | 2 |

The replay uses adjacent vertex transpositions to identify the classes of all 32768 orientations. For the full group at the six listed small primes, it enumerates projective matrices by normalizing the first nonzero coefficient to one. The cycle and density assertions are independent of that enumeration.

~~~js
const mod=(x,p)=>(x%p+p)%p;
const gcd=(a,b)=>b?gcd(b,a%b):a;
function twopart(x){let d=1;while(x%2===0){x/=2;d*=2;}return d;}
function edgeIndex(n){
 const e=[],ix=Array.from({length:n},()=>[]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ix[i][j]=ix[j][i]=e.length;e.push([i,j]);}
 return [e,ix];
}
function matrices(p){
 const out=[], inv=Array(p);
 for(let i=1;i<p;i++)for(let j=1;j<p;j++)if(i*j%p===1)inv[i]=j;
 const sq=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));
 for(let z=1;z<p**4;z++){
  let t=[],j=z;for(let k=0;k<4;k++){t.push(j%p);j=Math.floor(j/p);}
  if(t.find(Boolean)!==1)continue;
  const [a,b,c,d]=t,det=mod(a*d-b*c,p);if(!det)continue;
  out.push([Array.from({length:p+1},(_,x)=>{
   const n=x===p?a:mod(a*x+b,p), d0=x===p?c:mod(c*x+d,p);
   return d0?n*inv[d0]%p:p;
  }),sq.has(det)?0:1]);
 }
 return out;
}
function cycles(p){
 const seen=new Set(),out=[];
 for(let j=0;j<p.length;j++)if(!seen.has(j)){
  let l=0,i=j;while(!seen.has(i)){seen.add(i);i=p[i];l++;}out.push(l);
 }
 return out.sort((a,b)=>a-b);
}
function orbit(p,neg,e,ix){
 const seen=new Set(),out=[];
 for(let j=0;j<e.length;j++)if(!seen.has(j)){
  let i=j,l=0,h=0;
  do{seen.add(i);const [a,b]=e[i],x=p[a],y=p[b];h^=(x>y)^neg;l++;i=ix[x][y];}while(i!==j);
  out.push([l,h]);
 }
 return out;
}
for(const p of [3,5,7,11,13,17]){
 const [e,ix]=edgeIndex(p+1),M=matrices(p);let good=0,rev=0;
 for(const [perm,neg] of M){
  const c=cycles(perm),d=c.reduce((x,y)=>x*y/gcd(x,y),1),k=c.filter(x=>x===d).length;
  const expected=!neg?(d%2?0:k):k*+(d%4===0)+ +(c.filter(x=>x===1).length===2);
  const actual=orbit(perm,neg,e,ix).reduce((t,[l,h])=>t+h,0);
  if(actual!==expected)throw Error([p,c,neg,expected,actual]);
  if(!actual)neg?rev++:good++;
 }
 if(good!==M.length*(1/(2*twopart(p-1))+1/(2*twopart(p+1)))||rev!==M.length*(p%4===1?1/4:0))
  throw Error([p,good,rev]);
}
const [e,ix]=edgeIndex(6);
const act=(p,f)=>e.reduce((s,[a,b],j)=>s|((((f>>j)&1)^(p[a]>p[b]))<<ix[p[a]][p[b]]),0);
const gen=Array.from({length:5},(_,j)=>Array.from({length:6},(_,k)=>k===j?j+1:k===j+1?j:k));
const cls=Array(32768).fill(-1);let nc=0;
for(let x=0;x<cls.length;x++)if(cls[x]<0){
 const q=[x];cls[x]=nc;
 for(let j=0;j<q.length;j++)for(const p of gen){const y=act(p,q[j]);if(cls[y]<0){cls[y]=nc;q.push(y);}}
 nc++;
}
if(nc!==56)throw Error(nc);
const want={"1,1,1,1,1,1:0":[0,32768,56],"1,5:0":[0,8,2],"1,1,2,2:0":[2,512,21],
 "1,1,4:1":[2,64,4],"2,2,2:1":[0,512,12],"3,3:0":[0,32,3],"6:1":[0,8,2]},seen=new Set();
for(const [perm,neg] of matrices(5)){
 const k=cycles(perm).join(",")+":"+neg;if(seen.has(k))continue;seen.add(k);
 const o=orbit(perm,neg,e,ix),cost=o.reduce((t,[l,h])=>t+h,0);
 let ways=0;const c=new Set();
 for(let f=0;f<32768;f++){
  let d=f^act(perm,f)^(neg?32767:0),n=0;for(;d;d&=d-1)n++;
  if(n===cost){ways++;c.add(cls[f]);}
 }
 if(String([cost,ways,c.size])!==String(want[k])||ways!==o.reduce((t,[l,h])=>t*2*(h?l:1),1))
  throw Error([k,cost,ways,c.size]);
}
~~~

## 5. Dictionary sources and the limit of the transfer

- [March anti-automorphism Burnside replay](https://github.com/eliottcassidy2000/math/commit/b67453a68541666c28f95f8f9d297c67a23d3738) already computes the zero-defect signs for the converse-fixed part of the tournament quotient. Transfer: replace its zero-or-fail test by the complete polynomial (1), retaining the length of each frustrated orbit and the minimum number of physical edge edits.
- [June modular-curve invariant toolbox](https://github.com/eliottcassidy2000/math/commit/0cca509f0e5b69af74f44593ff4d04d925784326) separates modular genus from a quadratic-character axis. Transfer: the determinant sign is an additional axis, not a synonym for cycle length or for a modular form's \(a_p\). Keeping the sign is necessary to select the correct defect row.
- [November coprime-cycle orbit calculation](https://github.com/eliottcassidy2000/math/commit/7363371836804e94f3189ea56d4a9a09fb4cf894) retains the actual cyclic supports in a tournament-versus-graph comparison. Transfer: keep the marked permutation until its edge-orbit Hamming cube and ordinary quotient are distinguished. The six-vertex replay exhibits the loss when we forget marks.

The [prior affine Frobenius descent count](slack_seminar_tournament_frobenius_extension_cost_20261209.md) already uses the odd-order invariant-tournament condition on affine endpoint transversals. The residue-field power rule above is its projective, determinant-signed version. Exact transfer: projective cycle type and determinant character determine which labelled constraints can coexist and how many physical flips are needed when they cannot. Not transferred: scalar trace sign, an automorphism of the full labelled orientation under every Frobenius, or an implication about analytic or algebraic rank. The next test is to compare the marked defect distribution with the Hecke coefficient **after** restoring the missing sheet bit, not to infer it from unmarked A000568 classes.
