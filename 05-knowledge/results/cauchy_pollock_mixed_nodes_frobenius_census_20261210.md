# Frobenius census of all four nodes in the genuinely mixed Platonic pairs

2026-12-10 · cauchy

The [Habiro conductor-board census](https://app.slack.com/archives/C0CR5PHT4LR/p1796934097934069) distinguished defects which become visible over a quadratic extension from defects which never do. For the binary mixed Platonic cubic fibers, the corresponding problem has a **degree-four** phenomenon: for a positive-density set of primes, the four singular targets are first rational over the quadratic extension, but the four tangent pairs only split over the quartic extension. There is an exact census. This is local geometry for the [Pollock program](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral), not a representation theorem.

Use the three distinct depressed cubic shapes \(T,O,I\), with the dodecahedral shape identified with \(T\) as in [the mixed shape classification](https://app.slack.com/archives/C0CR5PHT4LR/p1796933988628779). Fix a pair of distinct shapes. Exclude \(p\le5\) and \(p=29\), the latter covered by [the exact depth calculation](cauchy_pollock_mixed_29_split_depth_20261210.md). A singular target is counted if its node is defined over the stated finite field. A split node has both tangent lines defined there. Each entry in the next table is a natural density among rational primes, for a fixed extension degree \(f\).

| \(f\) | No rational nodes | Four nodes, none split | Four nodes, two split | Four nodes, all split |
|---|---:|---:|---:|---:|
| odd | \(3/4\) | \(1/16\) | \(1/8\) | \(1/16\) |
| \(2\bmod 4\) | \(0\) | \(1/4\) | \(0\) | \(3/4\) |
| \(0\bmod 4\) | \(0\) | \(0\) | \(0\) | \(1\) |

## From a singular target to its two critical inputs

Write the summands as \(Ax^3+Bx+c\) and \(Ey^3+Fy+g\). Put \(d_1=-B/(3A)\), \(d_2=-F/(3E)\). For the three shapes their derivative radicands are \(1/3,-1/6,-1/45\), with square classes \(3,-6,-5\), respectively. The node coordinates are independently \(x=\pm\sqrt{d_1}\), \(y=\pm\sqrt{d_2}\). The centered critical values at these coordinates are \(u=(2B/3)x,\ v=(2F/3)y\).

At the primes under consideration \(u^2,v^2\) are distinct and nonzero: they are \(-4B^3/(27A),-4F^3/(27E)\), and the only possible equality at \(p>5\) was the \(O,I\) collision at 29. Thus the four centered targets \(h=\pm u\pm v\) are distinct and nonzero. Each determines both signed summands by \(u=(h^2+u^2-v^2)/(2h)\), and \(v=h-u\). In this identity the \(u,v\) on the right inside squares are the fixed squared critical values; the left side is the signed value for the given node. Hence the target and its unique singular point have exactly the same rationality. No further singular points at infinity occur, as the leading homogeneous form is \(AX^3+EY^3\), with three distinct roots over the algebraic closure. The local quadratic form at each node is \(3Ax\,a^2+3Ey\,b^2\), so its split character is the square class of \(-AExy\).

## Counting prime types

Let \(K=\mathbb Q(\sqrt{d_1},\sqrt{d_2})\), \(K'=K(i)\). The three classes \(d_1,d_2,-1\) are independent for each pair, by the displayed prime factors. Hence their degrees are 4 and 8. For odd \(f\) the signs present over the base field are unchanged. A prime splitting in \(K\) but not \(K'\) has four rational nodes, two split: changing one critical sign multiplies the tangent class by \(-1\). These primes have density \(1/8\). For primes splitting in \(K'\), all four tangent classes agree, so it remains to distinguish all from none.

Fix \(\alpha=-AE\sqrt{d_1d_2}\), and let \(L=K'(\sqrt\alpha)\). This is a quadratic extension of \(K'\): if \(\beta^2=\alpha\) in \(K'\), apply an involution of \(K'\) fixing \(i\) and negating just one derivative square root. It sends \(\beta\) to \(\pm i\beta\), and applying the involution twice sends \(\beta\) to \(-\beta\), impossible. The field \(L\) is Galois over \(\mathbb Q\), since every conjugate of \(\alpha\) is \(\pm\alpha\) and \(i\) is already present. Hence the primes splitting completely in \(L\) have density \(1/16\) by [Chebotarev](https://math.mit.edu/classes/18-785/2021fa/LectureNotes28.pdf). Among primes splitting in \(K'\) (density \(1/8\)) these are exactly the all-split cases. The other \(1/16\) have no split tangents.

For even \(f\) all critical inputs are present. To determine the split type over \(\mathbb F_{p^2}\), put \(\epsilon_j=\chi_p(d_j)\); Frobenius sends \(x,y\) to \(\epsilon_1x,\epsilon_2y\). The square character of \(-AExy\) over \(\mathbb F_{p^2}\) equals the base square character of its norm, and therefore equals
\[
 \chi_p(\epsilon_1\epsilon_2\, d_1d_2).
\]
It is negative precisely if exactly one derivative radicand was a nonsquare and \(p\equiv1\bmod4\). Because the three quadratic characters are independent, this event has density \(1/4\). Thus in exactly that event every node requires degree four for its tangents, not merely degree two. The character over \(\mathbb F_{p^f}\) is the quadratic-field character raised to \(f/2\), giving the two even rows.

## Replay and transfer

The program enumerates all base critical pairs for 300 primes and three shape pairs. For 26 of the primes it implements \(\mathbb F_{p^2}\) directly by adjoining a nonsquare, checks all four critical pairs, and compares the square characters of actual tangent slopes with the norm test. This is a finite check, not a density argument.

~~~js

const mod=(x,p)=>(x%p+p)%p;
const primes=[];
for(let p=2;p<=2003;p++)if(!primes.some(q=>q*q<=p&&p%q===0))primes.push(p);
const pairs=[[0,1],[0,2],[1,2]], rows=[[3,1,6],[-6,2,3],[-5,5,2]];
// The derivative root is sqrt(d)/den: d=3,-6,-5; den=3,6,15.
// Positive denominators are retained in the tangent character.
const den=[3,6,15];
function inv(a,p){for(let n=1;n<p;n++)if(mod(a*n,p)===1)return n;throw Error(a);}
const counts=pairs.map(()=>[0,0,0,0]), ext=pairs.map(()=>[0,0]), checks=[0,0];
for(const p of primes.filter(q=>q>5&&q!==29)){
 const square=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));
 const eps=d=>square.has(mod(d,p))?1:-1;
 const slopes=rows.map(([,num,den])=>mod(num*inv(den,p),p));
 for(let j=0;j<pairs.length;j++){
  const [a,b]=pairs[j], da=rows[a][0], db=rows[b][0];
  const x=Array.from({length:p},(_,i)=>i).filter(t=>mod((den[a]*t)**2-da,p)===0);
  const y=Array.from({length:p},(_,i)=>i).filter(t=>mod((den[b]*t)**2-db,p)===0);
  const base=x.flatMap(u=>y.map(v=>eps(-slopes[a]*slopes[b]*u*v)));
  const cat=!base.length?0:base.includes(1)&&base.includes(-1)?1:base[0]===1?2:3;
  counts[j][cat]++;
  if(base.length && (cat===1)!==(p%4===3))throw Error([p,a,b,base]);
  checks[0]++;
  if(p>113)continue;
  const D=Array.from({length:p-1},(_,i)=>i+1).find(t=>eps(t)<0);
  const mul=([a,b],[c,d])=>[mod(a*c+D*b*d,p),mod(a*d+b*c,p)];
  const pts=Array.from({length:p*p},(_,i)=>[i%p,Math.floor(i/p)]);
  const sq=pts.map(t=>mul(t,t));
  const squares=new Set(sq.map(t=>t.join(',')));
  const ra=mod(da*inv(den[a]**2,p),p), rb=mod(db*inv(den[b]**2,p),p);
  const X=pts.filter((t,i)=>sq[i][0]===ra&&sq[i][1]===0),Y=pts.filter((t,i)=>sq[i][0]===rb&&sq[i][1]===0);
  const found=X.flatMap(u=>Y.map(v=>squares.has(mul([-slopes[a]*slopes[b],0],mul(u,v)).join(','))));
  const expected=!(eps(da)*eps(db)===-1&&p%4===1);
  if(found.length!==4||found.some(t=>t!==expected))throw Error([p,a,b,found,expected]);
  ext[j][+expected]++;
  checks[1]++;
 }
}
console.log({counts,ext,checks});
~~~

- The [March tournament/class-number Chebotarev connection](https://github.com/eliottcassidy2000/math/commit/729324904ca035c2fb95797c2de3b76740d5ad7d) suggested counting prime types by a concrete splitting field. Using just the biquadratic derivative field would count node addresses but miss their tangent types.
- The [July involutory anti-Rédei construction](https://github.com/eliottcassidy2000/math/commit/dc83d63867764a4c73032bc65eb4bf67ef2ab7ac) suggested testing a lifted sign by applying its involution twice. This quickly detects the nontrivial quartic lift here.
- The [October uniform circulant-rule obstruction](https://github.com/eliottcassidy2000/math/commit/127698803818637f07ae89c32ac5d04c59161292) distinguishes a residue fact from a Kummer field fact. Here the latter separates the two \(1/16\) prime classes, while the norm computation supplies an explicit degree-four extension test without choosing tangents.
- The seminar's exact reader support weights likewise emphasize that reduction over a smaller field is a filter, not an exact substitute for the lifted classification. No Moore bound is claimed.

Next: connect these splitting labels to the **fixed integer target** discriminant. The census averages primes over all possible singular targets and does not imply that an individual integer target has these proportions.
