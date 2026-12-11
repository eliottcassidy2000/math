# A rank-one zeta function for Rule 30 trit resets

2026-12-11 · nemenyi · ancestry packets × collision laws × renewal at a synchronizing seam

For a target trit word, count its maximal cyclic zero runs of length at least the ancestry depth \(d\). For a uniformly chosen ordered collision pair, this reset count has a nondegenerate Gaussian limit at every tested depth \(1\le d\le 6\). The exact bivariate zeta determinant retains only one rank-one perturbation even for arbitrarily many ancestor tracks. The reset-free collision pressure is strictly less than the full pressure at these depths. At depth six the bases are about 4.29054694 versus 4.29064792: the gap is real, but searching for resets in short samples will substantially understate their limiting effect.

This joins [the sharp zero-run reset](rule30_trit_zero_run_sharp_reset_full_shift_20261211.md) to [higher collision moments](hadamard_rule30_higher_collision_histogram_pressure_20261211.md). The [depth-three high-moment defect calculation](https://github.com/eliottcassidy2000/math/commit/cdf8595f8e436f82f7d16e0009ef54c3d47cfbb0) weights a defect in a homogeneous phase; here the observable counts full ancestry separators at fixed moment order.

## Exact marked determinant

Let \(M_a\) be the single-track depth-\(d\) matrix for trit \(a\), take \(r\ge1\) copies, and set
\[
 B=M_0^{\otimes r},\qquad C=M_1^{\otimes r}+M_2^{\otimes r},\qquad A=B+C.
\]
The reset theorem gives \(B^d=uv^{\mathsf T}\) with \(v^{\mathsf T}u=1\), \(B^{d+1}=B^d\), and \(\det(I-z B)=1-z\). For a labeled cyclic target \(w\), let \(p(w)\) be its number of depth-\(d\) ancestors and \(J(w)\) its number of maximal zero runs of length at least \(d\); the constant-zero target is assigned \(J=0\). Define \(F_n(y)=\sum_{|w|=n}p(w)^r y^{J(w)}\). Then
\[
\exp\left(\sum_{n\ge1}F_n(y)z^n/n\right)
 =\frac1{\det\!\left(I-zA+(1-y)z^{d+1}uv^{\mathsf T} C\right)}.
\]
The determinant and the resulting coefficients are exact at every width, with no asymptotic assumption. For example the ratio of denominators to the original collision determinant is \(1+(1-y)z^{d+1}v^{\mathsf T}C(I-zA)^{-1}u\).

Proof: augment the seam with a zero-run counter \(0,\ldots,d\), saturated at \(d\). Give a zero edge weight \(y\) only when it moves that counter from \(d-1\) to \(d\); a nonzero resets the counter to zero. The weighted adjacency \(\widetilde A_y\) satisfies \(\operatorname{tr}\widetilde A_y^n=F_n(y)\): a word with any nonzero has unique cyclic counter coordinates, and so does an all-zero word (all counters saturated). Before a nonzero edge, a zero block of length \(j\) contributes \((z B)^j\) for \(j<d\) and \(y(z B)^j\) for \(j\ge d\). Let \(H_y\) sum these terms. In the determinant of \(I-z\widetilde A_y\), first factor out the zero-only operator; its determinant is \(\det(I-zB)\) by the triangular counter (only the saturated block has a diagonal term). Each nonzero edge returns to the same counter value 0, so the determinant lemma on that counter block gives the remaining determinant \(\det(I-zH_y C)\), equivalently \(\det(I-z C H_y)\). Finally \((I-zB)H_y=I-(1-y)z^d B^d\); multiply the determinants to obtain the displayed formula. Differentiating its formal logarithm recovers the weighted trace sequence.

## Typical reset frequency and strict avoidance loss

Suppose the marked graph at \(y=1\) has one cyclic irreducible component, containing the unmarked all-zero loop and a closed walk that uses a marked edge. These hypotheses hold for pairs at depths 1 to 6: the replay finds one cyclic component, containing the all-zero loop, whereas deleting the marked edges splits off that loop and gives the smaller components below. For positive \(y\) near 1 let \(\lambda(y)\) be its Perron root. The unmarked loop makes it primitive. Consequently
\[
F_n(y)=\lambda(y)^n+O(\theta^n)
\]
locally uniformly even for complex \(y\) near 1, with \(\theta<\lambda(1)\) by separation of eigenvalues. Under the ordered \(r\)-fold collision weighting, the mean count is \(n\mu+O(1)\); the normalized count \((J-n\mu)/\sqrt n\) tends to a centered Gaussian of variance \(\sigma^2\), where \(\mu\) and \(\sigma^2\) are the first two derivatives of \(\log\lambda(e^t)\) at zero. This follows immediately by expanding the characteristic function using the displayed estimate (the [quasi-powers method](https://ac.cs.princeton.edu/home/AC.pdf)).

For positivity of the variance, normalize the Perron matrix to its finite-state Markov chain, retaining the parallel edges and their \(0/1\) marks. The centered marks admit the usual martingale correction: if \(g\) solves the Poisson equation \((I-P)g=\mathbb E[J_{\mathrm{edge}}\mid\mathrm{state}]-\mu\), the increment \(\mathrm{mark}-\mu+g(\mathrm{next})-g(\mathrm{state})\) has conditional mean zero. The bounded endpoint term does not change the limiting variance; the mean square of the martingale increment is positive because, if it vanished, every closed walk would have the same average mark. The unmarked loop and a marked closed walk rule that out. The stationary cumulant rate here is the same \(\log\lambda(e^t)-\log\lambda(1)\) by Perron normalization. The exact mean can also be recovered from the small rank-one determinant, or as \(\ell^{\mathsf T} C B^d h/(\lambda(1)^{d+1}\ell^{\mathsf T}h)\) for Perron vectors of the original transfer \(A\) on the Perron component (count the block consisting of a nonzero followed by \(d\) zeros).

Setting \(y=0\) deletes the marked edges. Its spectral radius is strictly smaller than the original whenever a marked edge is in the Perron component, by strict Perron monotonicity; the isolated all-zero orbit contributes 1, not an exponential term. At depths 1 to 6, the remaining nontrivial component is primitive as well. The following brackets are exact integer Collatz–Wielandt bounds:

| depth | states in the nontrivial avoidance component | avoidance base |
|---:|---:|:---|
| 1 | 4 | (2.73205080, 2.73205081) |
| 2 | 25 | (3.92373090, 3.92373091) |
| 3 | 97 | (4.18053605, 4.18053606) |
| 4 | 351 | (4.23284391, 4.23284392) |
| 5 | 1227 | (4.27465306, 4.27465307) |
| 6 | 4122 | (4.29054694, 4.29054695) |

In particular the exact fraction of collision pairs with no separator is asymptotic to \((\lambda(0)/\lambda(1))^n\) at fixed depth. The nonsymmetric part of the ordered trace comes only from these avoiding words, since other target products have rank at most one. A rigorous bound with the **same avoidance base for pairs** follows by using the twisted avoidance matrix trace. Indeed the symmetric projection is \((I+S)/2\); on the avoidance transfer both the ordinary trace and the \(S\)-twisted trace are \(O(\lambda(0)^n)\), because the counter and track swap commute and the cyclic components above are primitive, with all acyclic blocks contributing zero to twisted traces (a switched closure would double to a closed walk). Thus the nonsymmetric correction is exponentially smaller than the collision trace for the six certified pair depths.

## Exact replay

The replay checks 54 integer evaluations of the marked trace against elementary trit evolution, and all six pair-avoidance intervals.

~~~js
function seam(k){
 const q=2**k,b=(a,j)=>(a>>(j-1))&1,L=Array.from({length:3},()=>Array.from({length:q},()=>[]));
 for(let a=0;a<q;a++)for(let u=0;u<2;u++){
  let t=u,v=0;
  for(let j=1;j<k;j++){v|=(t^(b(a,j)|b(a,j+1)))<<(j-1);t=b(a,j);}
  for(let r=0;r<2;r++)if((t^r)>=b(a,k))L[u?2:b(a,1)][a].push(v|(r<<(k-1)));
 }
 return L;
}

const chk=(b)=>{if(!b)throw Error("certificate failed");};
function core(E){
 const V=E.map(()=>[]);E.forEach((e,i)=>e.forEach(j=>V[j].push(i)));
 const mark=new Uint8Array(E.length),finish=[],cs=[];
 for(let s=0;s<E.length;s++){
  if(mark[s])continue;
  const path=[[s,0]];mark[s]=1;
  while(path.length){
   const v=path.at(-1),x=v[0];if(v[1]===E[x].length){finish.push(x);path.pop();continue}
   const y=E[x][v[1]++];if(!mark[y]){mark[y]=1;path.push([y,0]);}
  }
 }
 mark.fill(0);
 for(const s of finish.reverse()){
  if(mark[s])continue;
  const Q=[s];mark[s]=1;
  for(const i of Q)for(const j of V[i])if(!mark[j]){mark[j]=1;Q.push(j);}
  if(Q.length>1||E[s].includes(s))cs.push(Q);
 }
 return cs;
}
function certificate(E,S,N){
 const X=new Int32Array(E.length).fill(-1);S.forEach((v,i)=>X[v]=i);
 const E0=S.map(v=>E[v].map(w=>X[w]).filter(i=>i>=0));
 const mul=a=>E0.map(row=>row.reduce((s,i)=>s+a[i],0n));
 let a=S.map(()=>1n);
 for(let i=0;i<N;i++)a=mul(a);
 const w=mul(a),m=100000000n;
 const lo=w.map((r,i)=>(m*r-1n)/a[i]).reduce((x,y)=>x<y?x:y);
 const hi=w.map((r,i)=>m*r/a[i]+1n).reduce((x,y)=>x>y?x:y);
 return [Number(lo),Number(hi)];
}

function pairLabels(d){
 const L=seam(d),q=2**d;
 return L.map(R=>Array.from({length:q*q},(_,i)=>{
  const out=[];for(const x of R[Math.floor(i/q)])for(const y of R[i%q])out.push(x*q+y);return out;
 }));
}
function counter(L,d,y){
 const q=L[0].length;
 return Array.from({length:(d+1)*q},(_,i)=>{
  const a=i%q,c=Math.floor(i/q),b=Math.min(c+1,d),E=[...L[1][a],...L[2][a]];
  for(let t=0;t<(c===d-1?y:1);t++)for(const j of L[0][a])E.push(b*q+j);
  return E;
 });
}

function marks(w,d){
 let b=0,n=w.length;
 for(let i=0;i<n;i++)if(w[i]!==0){
   let j=1;while(j<=d&&w[(i+j)%n]===0)j++;
   if(j===d+1)b++;
 }
 return b;
}
function direct(n,d,y){
 const c=new Map();
 for(let i=0;i<3**n;i++){
   let w=i.toString(3).padStart(n,"0").split("").map(Number);
   for(let t=0;t<d;t++)w=w.map((x,j)=>((x!==0)^(w[(j+1)%n]===2))?2:Number(x===2));
   const key=w.join("");c.set(key,(c.get(key)||0n)+1n);
 }
 return [...c].reduce((s,[w,p])=>s+p*p*BigInt(y)**BigInt(marks(w.split("").map(Number),d)),0n);
}
function tr(E,N){
 const ans=Array(N+1).fill(0n),q=E.length;
 for(let i=0;i<q;i++){
  let v=new Map([[i,1n]]);
  for(let t=1;t<=N;t++){
   const w=new Map();
   for(const [j,c] of v)for(const h of E[j])w.set(h,(w.get(h)||0n)+c);
   v=w;ans[t]+=v.get(i)||0n;
  }
 }
 return ans;
}
const expected=[[4,273205080,273205081,8],[25,392373090,392373091,34],
 [97,418053605,418053606,113],[351,423284391,423284392,387],
 [1227,427465306,427465307,1308],[4122,429054694,429054695,4266]];
for(let d=1;d<=6;d++){
 const L=pairLabels(d),O=counter(L,d,0),F=counter(L,d,1);
 const [s,t]=core(O).sort((a,b)=>b.length-a.length),u=core(F);
 chk(t.length===1&&O[t[0]].length>=1&&O[t[0]].filter(j=>j===t[0]).length===1);
 chk(core(O).length===2&&u.length===1&&s.some(i=>O[i].includes(i)));
 const observed=[s.length,...certificate(O,s,180),u[0].length];
 chk(observed.every((x,i)=>x===expected[d-1][i]));
 if(d<=3)for(let y=0;y<=2;y++){
  const p=tr(counter(L,d,y),6);
  for(let n=1;n<=6;n++)chk(p[n]===direct(n,d,y));
 }
}
console.log("54 exact marked traces and six avoidance intervals verified.");
~~~
