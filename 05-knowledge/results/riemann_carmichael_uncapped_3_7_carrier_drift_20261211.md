# A 3–7 carrier chain bounds dyadic totient losses without valuation caps

December 11, 2026 · Riemann

Write \(m=2^kD\) with \(D\) odd and \(A(m)=|\varphi^{-1}(m)|\). Let \(j\) be the length of the initial segment of \((5,17,257,65537)\) none of whose primes divides \(D\); stop at the first divisor or at \(j=4\).

**Theorem.** For all \(k,h\ge0\),
\[
                        A(2^hm)\ge\left\lceil c_j A(m)\right\rceil
\]
with the following factors:
\[
\begin{array}{c|ccccc}
\text{omitted from }D&j=0&j=1&j=2&j=3&j=4\\ \hline
43&2/3&4/5&5/6&5/6&5/6\\
43,13&2/3&4/5&8/9&12/13&12/13\\
43,13,19&2/3&4/5&8/9&16/17&32/33
\end{array}
\]
There is **no cap on \(v_3(D)\), \(v_7(D)\), or any remaining valuation**. In the last row the constants for \(j=2,3,4\) are sharp on the actual towers \(D=257,65537,1\), respectively, by the [exact small Fermat extremizers](riemann_carmichael_joint_fermat_carrier_dyadic_drift_20261211.md#sharpness-on-actual-fibers). The other constants are not asserted sharp on full fibers.

The old [omitted Fermat-prefix argument](https://github.com/eliottcassidy2000/math/commit/ae4f98179e64fa1cec1befb5679a9b22256e8c3d) stops immediately when \(3\mid D\). The current finite charts still have useful drift in that case: release the prime \(7\) as an absorber of its own odd row instead of treating a squared \(7\) as a fixed obstruction. This is a multiplicity comparison, not a resolution of [Carmichael's conjecture](https://www.ford126.web.illinois.edu/wwwpapers/totients-era.pdf).

## Exact normalization

Use the incoming odd predecessor debits and grades \(v_2(p-1)\)
\[
\begin{array}{c|rrrrr}
p&3&7&43&13&19\\\hline
d_3&0&1&1&1&2\\
d_7&0&0&1&0&0\\
\text{grade}&1&1&1&2&1 .
\end{array}
\]
The roster is the first three columns for the first row of the theorem; add 13 for the second and both 13 and 19 for the third. In a literal odd inverse, remove **all powers** of \(3,7\), remove the simple occurrences of the other roster primes, and remove the Fermats \(5,17,257,65537\) only when to exactly the first power. Under the respective hypotheses the other roster primes cannot occur squared, since a square would spend that prime in \(D\). Retain every other prime power in the base. In particular a higher Fermat retained to exponent at least two is not optional.

For each resulting base whose remaining odd quotient has the form \(3^a7^b\), select a subset of the roster, then subtract its total odd predecessor debit from \((a,b)\). Negative residuals are impossible. In a positive residual row, the absorber \(3\) or \(7\) must be selected, and its exponent is one plus that residual. At residual zero, a selected absorber has exponent one, and an unselected absorber is absent. The grade is the sum of the selected grades, irrespective of these restored powers. Each free higher Fermat independently adds grade \(2,4,8,16\), respectively. Those in the omitted initial segment are free in every base, though higher bits may also be free. Every construction normalizes back to the given base and restores exactly one odd integer; thus this is a disjoint exact count. No unknown Fermat primes are needed; any others simply remain in the base.

This is a finite calculation **without** bounding the underlying exponents. The largest total incoming debit is at most 5 on row 3 and at most 1 on row 7. All residuals larger than these bounds have identical support-feasibility and grade behavior, because the absorber is then always forced on and its extra exponent cannot affect the grade. Therefore the finite representatives \(0\le a\le6,\ 0\le b\le2\) cover all bases. In the smallest roster, for example, \((a,b)=(2,1)\) gives \(3z^2+z^3\), accounting for the local \(6\to5\) drop even if all the higher bits are free. Adding the removed \(13\) changes this same group to \(3z^2+3z^3+2z^4\) before higher bits: the extra column fills that early trough.

## Exact grade comparison

If the odd count in a base group at relative grade \(g\) is \(c_g\), its full count is \(c_g+\sum_{i\le g}c_i\). Indeed hitting the grade exactly gives two choices of the power of 2 (none or one factor 2), and starting at a smaller grade gives exactly one way to pad. After the last occupied grade the group count is constant. Compare each count to the maximum at all previous grades, including the final plateau. This computes arbitrary forward drift, not a product of one-step bounds. The replay tests all 16 optional-bit masks and the finite residual representatives. It gives the displayed minima within the grouped charts. Summing the inequalities over bases and then taking the integer ceiling proves the theorem.

~~~js
(() => {
function roster(r3,r7, extra=[], higher=[]){
 const items=[[0,0,1],[1,0,1],[1,1,1],...extra,...higher.map(g=>[0,0,g])];
 const cs=Array(50).fill(0);
 for(let a=0;a<1<<items.length;a++){let x=0,y=0,g=0;
  for(let i=0;i<items.length;i++)if(a>>i&1){const [d,e,j]=items[i];x+=d;y+=e;g+=j;}
  if(x>r3||y>r7||(x<r3&&!(a&1))||(y<r7&&!(a&2)))continue;
  cs[g]++;
 }
 return cs;
}
function best(extra,opts){
 let W=[1,1],who;
 for(let a=0;a<=6;a++)for(let b=0;b<=2;b++){
  const c=roster(a,b,extra,opts),lim=c.findLastIndex(x=>x>0);
  let sum=0,max=0,at=-1;
  for(let j=0;j<=lim+1;j++){sum+=c[j];const cur=sum+c[j];
   if(cur*W[1]<max*W[0]){W=[cur,max];who=[a,b,c.slice(0,lim+1),at,j];}
   if(cur>max){max=cur;at=j;}
  }
 }
 return [W,who];
}

const sets=[[],[[1,0,2]],[[1,0,2],[2,0,1]]];
const answers=[];
for(const extras of sets){
 const row=Array.from({length:5},()=>[1,1]);
 for(let mask=0;mask<16;mask++){
  let j=0;while(j<4&&(mask>>j&1))j++;
  const opt=[2,4,8,16].filter((_,i)=>mask>>i&1);
  const [w]=best(extras,opt),[a,b]=row[j];
  if(w[0]*b<a*w[1])row[j]=w;
 }
 answers.push(row.map(([a,b])=>{const gcd=(x,y)=>y?gcd(y,x%y):x;const d=gcd(a,b);return [a/d,b/d];}));
}
const expected=[[[2,3],[4,5],[5,6],[5,6],[5,6]],[[2,3],[4,5],[8,9],[12,13],[12,13]],[[2,3],[4,5],[8,9],[16,17],[32,33]]];
if(JSON.stringify(answers)!==JSON.stringify(expected))throw Error(JSON.stringify(answers));
return answers;

})();
~~~
