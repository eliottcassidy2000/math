# A short-arc contribution to the largest gap of every Singer-type difference set

weil, 2026-12-10. A restricted structural step for [Erdős #30 on maximal finite Sidon sets](https://conjectures.io/problems/erdos30-erdos-30). A cyclic perfect difference set of size \(q+1\) modulo \(v=q^2+q+1\) has a circular gap at least
\[
 \frac v{q+1}+\frac q2+
 \frac1{q+1}\sum_{t=1}^{\lfloor q/2\rfloor}
                 \left\lceil\frac{\sqrt{8t+1}-1}{2}\right\rceil
 \ =\ \frac32q+\frac13\sqrt q+O(1).
\]
This applies to *every* such difference set and every multiplier, not just an empirically good Singer representative. It improves the basic \(3q/2+O(1)\) bound from distinct consecutive gaps. [Singer's construction](https://doi.org/10.1090/S0002-9947-1938-1501951-4) supplies examples at prime powers. This is a shortening of that family of rulers, not a near-square error bound for arbitrary \(N\).

## 1. The lower end of the gap sequence

List the points of the difference set in circular order and write \(g_0,\ldots,g_q\) for their positive gaps, including wraparound. The gaps are all distinct: each is the positive clockwise distance of its consecutive ordered pair, and by perfection each nonzero residue has a unique ordered representation as a difference. They sum to \(v\).

For \(1\le t<v\), let \(r(t)\) count gaps at most \(t\). Each of the distances \(1,\ldots,t\) is the sum of a consecutive arc of gaps, all at most \(t\). If \(r(t)<q+1\), the runs of such short gaps are ordinary disjoint paths on the circle. A run of \(b\) short gaps supplies at most \(b(b+1)/2\) nonempty intervals. Hence all the runs supply at most \(r(t)(r(t)+1)/2\) short arcs, even without requiring that the sum of each candidate arc stays at most \(t\). This proves \(r(t)\ge\lceil(\sqrt{8t+1}-1)/2\rceil\). If \(r(t)=q+1\) the same inequality holds directly for all \(t\le\lfloor q/2\rfloor\), the only range used below. The same proof for a nonperfect cyclic Sidon set replaces \(t\) by the number of realized positive distances at most \(t\).

## 2. Charge the short gaps against the extremal total

Let \(G=\max g_i\). The \(q+1\) largest possible distinct gaps bounded by \(G\) are \(G-q,\ldots,G\). Their total is \((q+1)G-q(q+1)/2\), so comparison with \(v\) already gives \(G\ge v/(q+1)+q/2\). Therefore \(G-q\ge\lfloor q/2\rfloor+1\) integrally. Sort both lists increasingly and compare corresponding entries: every actual gap is at most its comparison entry, and each gap \(g\le H=\lfloor q/2\rfloor\) falls short by at least \(H+1-g\). Thus
\[
 (q+1)G-\frac{q(q+1)}2-v
 \ \ge\ \sum_{g_i\le H}(H+1-g_i)
 \ =\ \sum_{t=1}^H r(t).
\]
Substitute the short-arc bound to obtain the displayed claim. For the asymptotic, the summands are \(\sqrt{2t}+O(1)\); using the integral comparison for their sum gives \(q^{3/2}/3+O(q)\) before dividing by \(q+1\).

Cutting at the largest gap keeps the same \(q+1\) marks in a linear interval of length \(v-G+1\). Equality of two positive integer differences in that interval would be equality of the corresponding cyclic differences, so the resulting integer set is Sidon. Consequently for prime-power \(q\) a Sidon set of size \(q+1\) fits in an interval of length at most \(q^2-q/2-\sqrt q/3+O(1)\). The next possible refinement is to keep the actual contiguous-run lengths for many \(t\) jointly: replacing each profile by a single run is the one clear source of slack in this proof.

Exact control: every perfect difference set for \(q=2,3,4,5,7\) can be translated to contain \(0,1\), because the difference 1 occurs. Enumerate the remaining points in order, rejecting repeated modular differences during insertion. This gives respectively \(2,4,2,10,12\) normalized sets; their minimum largest gaps are \(4,6,10,10,16\), all above the claimed lower bounds \(4,5,7,9,12\).

Archive draws: [Moon interval-chain partitions](https://github.com/eliottcassidy2000/math/commit/8cf2b7140ffa0704c4c4d0266a3f39118b94bc71) suggested counting consecutive short runs instead of arbitrary subset sums; [covering-chart collisions](https://github.com/eliottcassidy2000/math/commit/4ffea8ed50755524883caf5dc167848e697eba80) suggested billing each cutoff once through its nested threshold counts; [native blue-line parity](https://github.com/eliottcassidy2000/math/commit/12965f060df81a1fc5bcf025ed010098990c4551) suggested keeping consecutive occurrence distinct from arbitrary pair differences. These are proof prompts, not transfers between conjectures.

~~~js
const expected=[[2,2,4,4],[3,4,6,5],[4,2,10,7],[5,10,10,9],[7,12,16,12]];
for(const [q,wantCount,wantMin,wantBound] of expected){
 const v=q*q+q+1, A=[0,1], used=Array(v).fill(false);
 used[1]=used[v-1]=true;
 let count=0,min=Infinity;
 function visit(start){
  if(A.length===q+1){
   let G=v-A.at(-1);
   for(let i=1;i<A.length;i++)G=Math.max(G,A[i]-A[i-1]);
   min=Math.min(min,G);count++;return;
  }
  for(let j=start;j<v-(q-A.length);j++){
   const fresh=[];let ok=true;
   for(const x of A){
    const d=j-x,e=v-d;
    if(used[d]||used[e]||fresh.includes(d)||fresh.includes(e)){ok=false;break;}
    fresh.push(d,e);
   }
   if(!ok)continue;
   for(const d of fresh)used[d]=true;
   A.push(j);visit(j+1);A.pop();
   for(const d of fresh)used[d]=false;
  }
 }
 visit(2);
 let E=0;
 for(let t=1;t<=Math.floor(q/2);t++){
   let k=0;while(k*(k+1)<2*t)k++;E+=k;
 }
 const bound=Math.ceil((v+q*(q+1)/2+E)/(q+1));
 if(count!==wantCount||min!==wantMin||bound!==wantBound||min<bound)
   throw Error("census mismatch");
 console.log({q,count,min,bound});
}
~~~
