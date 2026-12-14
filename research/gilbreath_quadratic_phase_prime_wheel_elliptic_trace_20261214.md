# Periodic first differences produce a three-phase elliptic prime wheel

[Littlewood's prime-wheel budget](https://github.com/eliottcassidy2000/math/blob/ef03868fe743190a1bef092d6906d355269f5065/research/gilbreath_actual_gap_wheel_period_obstruction_and_quadratic_barrier_20261214.md) excludes long repeated top-gap blocks by their linear residue drift. A periodic *signed first difference* of the half-gaps instead has several quadratic prime-label phases. Two such phases can fill an odd wheel only at 3 and 5 in the nondegenerate case. Three phases can do so up through 17; beyond that they always leave a hole. The three-phase hole count is an exact elliptic Frobenius trace with an explicit center correction.

## Convert phases before testing the wheel

Suppose signed first differences of the half-gaps \(g_i\) repeat with period \(P\) and sum \(B\) per period, so \(g_{i+P}=g_i+B\). Put \(S_i=\sum_{0\le j<P}g_{i+j}=S_0+iB\). Labels measured from the first prime (so an arbitrary common translation is ignored) satisfy, in phase \(i\),
\[
 X_{i+nP}=X_i+2nS_i+PB\,n(n-1).
\]
This follows by adding the next period's actual gaps, not by assuming anything about the absolute-value comparison choices. At odd \(p\nmid PB\), completing the square gives the image of phase \(i\) as
\[
 v_i+PB\cdot(\mathbf F_p)^2,\qquad
 v_i=X_i-\frac{(2S_i-PB)^2}{4PB}.
\]
If \(p\mid PB\), use the original linear expressions: any nonzero \(S_i\bmod p\) fills the field; otherwise only the phase constants occur. In particular if \(p\mid B\), every phase has the same slope \(2S_0\). A sufficiently long actual prime block avoiding the wheel prime \(p\) cannot have such a full wheel. Acting on phases with arbitrary translations would change the centers and is not licensed by the shape of the gap recurrence.

## Two and three distinct centers

For two distinct centers the intersection of two translates of \(A(\mathbf F_p)^2\), with \(A=PB\ne0\), has cardinality
\[
 (p+1+\chi((v_2-v_1)/A)+\chi((v_1-v_2)/A))/4.
\]
This follows by writing the indicator of the squares including zero as \((1+\chi(x)+[x=0])/2\) and using the two-root character sum \(-1\). The latter counts \(y^2=(x-a)(x-b)\) for \(a\ne b\) by the invertible change to a product of two coordinates equal to a nonzero constant. The union is full exactly when the intersection has size one. Thus \(p=3\) always covers for distinct centers, \(p=5\) covers exactly when the normalized center difference is a nonsquare, and \(p\ge7\) never covers.

For three distinct centers put \(\sigma=\chi(A)\) and \(K=\#\{i:\chi(v_i-v_j)=-\sigma\text{ for both }j\ne i\}\). Define \(E:y^2=\prod_i(x-v_i)\) and \(a_p=p+1-\#E(\mathbf F_p)\) (including infinity). Then the exact number of omitted classes is
\[
 U=\frac{p-3+\sigma a_p-4K}{8}.
\]
Away from the centers multiply the three indicators \((1-\sigma\chi(x-v_i))/2\); collect the singleton sums (zero), the three pair sums (each \(-1\)), and the cubic sum \(-a_p\). Each center counted by \(K\) contributes a spurious \(1/2\) and must be removed. [Hasse's bound](https://ocw.mit.edu/courses/18-783-elliptic-curves-spring-2021/5e4e3bd15c9a81db2ac186628da095bf_MIT18_783S21_notes7.pdf) gives \(U>0\) for \(p>25\); at \(p\equiv3\bmod4\) the center condition is a sink or source condition in a tournament, so \(K\le1\) and the result already holds for \(p\ge19\) in that class. In particular all primes \(p\ge19\) have a hole when there are at most three centers. For the remaining primes the normalized triples \((0,1,\lambda)\) and both square classes of \(A\) give a short exact replay below (counts of covering pairs \((\sigma,\lambda)\): 6, 8, 6, 5, 3 at \(p=5,7,11,13,17\)). Here \(p=3\) is degenerate for an actual three-phase tape. Repeated centers reduce to the smaller cases. The trace is indispensable for the exact number of holes; a shared nonzero quadratic coefficient alone does not determine it.

## Two admissible infinite patterns of shapes, and actual finite windows

These statements are prime-wheel admissibility, not actual infinite prime progressions:

- \(P=2\), first gaps \((5,1)\), drift \(B=1\). The signed first differences are \((-4,5)\) repeated; the absolute first row is \(4,5,4,5,\ldots\), the **second row is constantly 1**, and the next row is zero. The two small nondegenerate primes 3 and 5 both leave a hole by the center test; for all larger odd primes there is automatically a hole. Thus every fixed prefix is admissible, even though the top gaps are not an arithmetic progression.
- \(P=3\), first gaps \((3,2,1)\), drift \(B=3\). The signed first differences repeat \((-1,-1,5)\). The absolute first and second rows are periodically \((1,1,5)\) and \((0,4,4)\). The degenerate phase at 3 and the nondegenerate small wheels through 17 each leave a hole; all larger primes are covered by the elliptic estimate. Every fixed prefix is admissible. The lower square colors here are from mixed phases, not a constant top-gap progression.
- Actual finite consecutive windows: \(185527,185531,185533,185539,185543,185551,185557,185567\) give seven half-gaps with first pair \((2,1)\), \(P=2,B=1\), and a constant second row of ones. The nine primes \(5265851,5265853,5265859,5265881,5265889,5265901,5265929,5265943,5265961\) give eight half-gaps with initial triple \((1,3,11)\), \(P=3,B=3\). Both lists are trial-division checked with all intervening integers tested. They are not asserted to extend.

For either admissible shape, Dickson plus the standard skipped-offset CRT cover would realize each fixed prefix on actual consecutive primes: the named finite offsets are admissible, and assign one fresh prime larger than the packet diameter to each unnamed intervening offset. The conversion is conditional. This strengthens the second-row barrier to **nonmonotone** top tapes; it is not a bound on the actual moving last-black depth. The Weil exact-tail translation bound and Hardy/Fermat's odd signed lifts retain other information these quadratic offset wheels do not.

The [elliptic trace atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-quintic-elliptic-trace.md) motivated computing the trace coefficient rather than just marking a wheel as admissible. Three older draws: [polygonal summand graph](https://github.com/eliottcassidy2000/math/blob/892678d380afefece009d99b39445e2add9cb201/07-reflections/summand-graph-fermat-zeckendorf.md) suggested preserving quadratic shape after combining arithmetic axes; [two-entry Fibonacci funnels](https://github.com/eliottcassidy2000/math/blob/4ed40bd587d0939c0c4083f5ef59ffd185cefeca/05-knowledge/results/two_entry_funnels_20261103/READY.md) supplied the bookkeeping distinction between several periodic phase classes and a scalar itinerary; [crossed two-prime rail](https://github.com/eliottcassidy2000/math/blob/a1f7cd45aa6ec91c9026de7a2b7066d5a68da713/05-knowledge/results/chanpak_hadwiger_planar_folds_20261122/TWO-PRIME-RAIL.md) motivated checking the degenerate prime independently of the generic recurrence. These are dictionary transfers, not identifications of the problems.

### Exact small-wheel replay

```javascript
const mod=(a,p)=>(a%p+p)%p;
function ch(x,p){const y=mod(x,p);if(y===0)return 0;for(let a=1;a<p;a++)if(a*a%p===y)return 1;return -1;}
function missing(p,V,sg){return Array.from({length:p},(_,x)=>x).filter(x=>V.every(v=>ch(x-v,p)===-sg)).length;}
const stats=[];
for(const p of [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]){
 const covers=[];let nc=0,min=p;
 for(const s of [-1,1])for(let a=2;a<p;a++){
  const V=[0,1,a],S=Array.from({length:p},(_,x)=>ch(x*(x-1)*(x-a),p)).reduce((u,v)=>u+v,0);
  const K=V.filter(v=>V.every(w=>w===v||ch(v-w,p)===-s)).length;
  const U=(p-3-s*S-4*K)/8;
  if(U!==missing(p,V,s))throw Error(JSON.stringify({p,s,a,S,K,U}));
  if(!U){nc++;if(covers.length<5)covers.push([s,a]);}
  min=Math.min(min,U);
 }
 stats.push({p,nc,min,covers});
}
console.log(stats);
function phase(p,h,B){
 const P=h.length,S=h.reduce((a,b)=>a+b,0);let x=0,C=new Set();
 for(let i=0;i<P;i++){for(let n=0;n<p;n++)C.add(mod(x+2*n*(S+i*B)+P*B*n*(n-1),p));x+=2*h[i];}
 return C.size;
}
for(const [h,b] of [[[5,1],1],[[3,2,1],3]])
 for(const p of [3,5,7,11,13,17])if(phase(p,h,b)>=p)throw Error("claimed wheel hole");
const prime=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;};
for(const [p,P,B] of [[[185527,185531,185533,185539,185543,185551,185557,185567],2,1],
 [[5265851,5265853,5265859,5265881,5265889,5265901,5265929,5265943,5265961],3,3]]){
 const full=[];for(let n=p[0];n<=p.at(-1);n++)if(prime(n))full.push(n);
 const g=p.slice(1).map((x,i)=>(x-p[i])/2);
 if(full.join()!==p.join()||g.slice(P).some((x,i)=>x!==g[i]+B))throw Error(p);
}

```
