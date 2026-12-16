# From the Pythagorean four-port solid to a five-bit fault model

There are two exact geometric moves and a separate coding move here. The coding move models extra independent reads; it does not assert that the original Collatz square contains them.

## A triangle really does give a tetrahedral four-port chart

For \(a^2+b^2=c^2\), take the four points
\[
(a,b,c),\quad(a,-b,-c),\quad(-a,b,-c),\quad(-a,-b,c).
\]
The three even sign flips, with the identity, act simply transitively. Join every pair: this is a tetrahedron with congruent faces (a disphenoid), not in general a regular tetrahedron. The three opposite-edge pairs have squared lengths \(4(b^2+c^2)\), \(4(a^2+c^2)\), and \(4(a^2+b^2)=4c^2\). The last pair has integer length \(2c\). The three nonidentity flips are literal directions out of the marked parent port. They provide labels for the three Berggren child slots, not a claim that the Berggren maps themselves are commuting involutions or that the underlying tree has acquired tetrahedron edges.

For diameter two, the actual degree-two Moore graph is \(C_5\), while the degree-three one is Petersen. Label a pentagon by \(\mathbb Z/5\) and take the disjointness graph on its ten unordered pairs. The five diagonal pairs \(\{i,i+2\}\) induce \(C_5\) by steps \(i\mapsto i\pm1\). The five adjacent pairs \(\{i,i+1\}\) induce the second pentagon by steps \(i\mapsto i\pm2\). A diagonal pair \(\{i,i+2\}\) has just one additional neighbor, \(\{i+3,i+4\}\), supplying the perfect matching between the two shores. Each pair has degree 3 because its complement has 3 elements. Nondisjoint distinct pairs have union of size 3 and hence a unique common neighbor, giving diameter 2 and no triangles or quadrilaterals. The corresponding Platonic realization is the [antipodal quotient of the dodecahedron, not the dodecahedron itself](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/double-covers-of-graphs/4C6C74E71345E1C2C1048853BF638F4D). Thus the useful bridge is three remaining ports on a five-label carrier, not a formula saying graph degree or number of sides automatically gives fault tolerance.

One clean mod-2 check on the analogy: edge data that are XOR differences of vertex labels have parity zero around a polygon. Flipping all three triangle edges or all five pentagon edges changes that cycle bit; both are genuine odd twists. Putting the original three differences into a pentagon and making the other two coordinates mere checks does **not** make five independent differences. Likewise an antipodal cover does not supply independent reports if each pair of lifts shares one fault.

## An exact five-private-bit model

Extend the [physical three-bit, one-error bank](https://github.com/eliottcassidy2000/math/blob/e3346d3d4650a495406b4431989df251f8d3fea3/research/collatz-hidden-scale-adaptive-one-bit-error-exact-budget.md) as an abstract read problem. Exactly one of \(G\) bands is active; identify class A or B, not its scale. Each band has **three physically distinct A-only bits, two physically distinct B-only bits, and at least three distinct common locators**. Inactive reports are zero. The adversary may falsify up to two individual bit reports, and no physical bit can be reread. Then
\[
\begin{array}{c|ccc}
 &G=1&G=2&G\ge3\\
\text{adaptive} &5&8&3G\\
\text{fixed} &5&10&5G
\end{array}
\]
The fixed bank uses all five private bits of each band. Its opposite classes differ at distance five within a band and also across bands (three A deviations plus two B deviations on disjoint supports). Omitting any private bit leaves a same-band pair at distance at most four, making a two-error ambiguity. On the all-zero transcript, excluding a class requires at least three deviations from every scale of that class, hence at least \(3G\) total reads. With one band, the two candidates can both survive any four-read adaptive transcript by balancing the contradictions on informative bits, so five is exact.

For \(G\ge4\), query three locators in the first band.

* **000:** discard the band, retaining two errors for the others. Induction costs \(3+3(G-1)\).
* **111:** the active band is found; its five private bits correct two errors. Total eight.
* **One 1:** an active first band has already spent both errors, whereas an active outside band has at most one left. Read one A-only and one B-only bit locally. On 00 discard the local band and use the known one-error strategy on the other \(G-1\) bands. If one bit is 1, read a second copy of that type. A second 1 certifies the class; otherwise the band is ruled out and the outside error has been spent. The worst cost is \(\max(5+2(G-1),6+G-1)\). Here the one-error bank can use two of the A bits, one B bit and two locators, exactly as in the original model.
* **Two 1s:** an active first band has one possible error left; an active outside band is now noiseless. Read two A-only and two B-only bits. Their three possible truths (A, B, outside) have A/B distance four and local/outside distance two, enough to distinguish with those unequal error budgets. If outside, one A bit per remaining band determines the class without errors. Total at most \(G+6\).

For \(G\ge4\) every total is at most \(3G\). The small cases come from the exact replay below, which separately rules out seven for \(G=2\) even granting seven locators per band, and finds a nine-read strategy for \(G=3\). No depth-seven tree can use more than seven locators in one band, so that lower proof covers any surplus locators.

~~~js
function solve(G,K,L){
 const memo=new Map();
 const cmp=(a,b)=>{for(let i=0;i<5;i++)if(a[i]!==b[i])return a[i]-b[i];return 0;};
 function go(s,k){
  if(s.every(v=>v[0]<0)||s.every(v=>v[1]<0))return true;
  if(!k)return false;
  const key=k+":"+s.map(v=>v.join(",")).join(";");
  if(memo.has(key))return memo.get(key);
  for(let i=0;i<G;i++){
   if((i&&s[i].join()===s[i-1].join())||(s[i][0]<0&&s[i][1]<0))continue;
   for(let q=2;q<5;q++)if(s[i][q]){
    const after=r=>s.map((t,j)=>[
      Math.max(-1,t[0]-+(r!==+(i===j&&q!==3))),
      Math.max(-1,t[1]-+(r!==+(i===j&&q!==2))),
      ...t.slice(2).map((v,h)=>v-+(i===j&&h+2===q))
    ]).sort(cmp);
    if(go(after(0),k-1)&&go(after(1),k-1)){memo.set(key,true);return true;}
   }
  }
  memo.set(key,false);return false;
 }
 return go(Array.from({length:G},()=>[2,2,3,2,L]),K);
}
if(solve(2,7,7)||!solve(2,8,3)||!solve(3,9,3))throw Error("small cases");
~~~

Equivalently: a 3-to-5 upgrade changes one-fault correction to two-fault correction **if and only if the added measurements actually raise the minimum opposite-class distance to five in the specified bank**. The pentagon is a way to design and label such a bank, not a reason to treat two bits of one faulty Collatz cell as separate faults. On the already established physical radius, the same-band distance is still three, hence two errors remain impossible to correct. The open transfer is to find a larger aperture supplying the needed private and locator bits in distinct physical fault groups.
