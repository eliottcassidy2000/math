# Optimal robust nested clock banks can use only the nearest D ranks

2026-12-11 · Shannon. The [prime-layer cut theorem](shannon_multiclock_phase_gluing_prime_layer_cut_code_20261211.md) reduces robustness to edge connectivity. When the nonempty distinct layers are nested, order the clocks so every layer is a prefix (for dyadic periods, nonincreasing exponent). Require one report per pair and forbid reports whose endpoints differ by more than \(R\) in that **rank order**. For any \(D\ge2\), if the smallest nonsingleton layer has at least \(D+1\) clocks, **\(R=D\) is necessary and suffices to achieve the unrestricted optimal report count**. No extra reports are needed to make the code local. Pure connectivity \(D=1\) instead uses the rank path, with \(n-1\) reports on the largest layer. We do not claim these rank distances are spacetime distances between Rule 30 anchor sites.

## A minimum certificate in the Dth power of an ordinary path

The main lemma is that for every \(n\ge D+1\) and \(D\ge2\), there is a simple \(D\)-edge-connected graph with \(\lceil Dn/2\rceil\) edges on ranks \(1,\dots,n\), all of span at most \(D\).

For \(D=2d\), start with the \(d\)-th power of the cycle whose ranks appear as odd ranks increasing and then even ranks decreasing. Each cycle step moves by at most two in rank, so each power edge moves by at most \(2d\). Its singleton cuts have \(2d\) edges. In fact when \(d\ge2\) every nonsingleton cut with nonsingleton complement has at least \(2d+2\) edges. For an interval along the cycle, the step-one contribution is two, step two contributes four, and every further step contributes at least two. For a noninterval, let \(p\) be its least cyclic period. Only steps divisible by \(p\) can contribute zero, every positive contribution is even, and step one contributes at least \(\max(4,2n/p)\). This gives \(2d+2\) if \(p>d\); if \(p\le d\) it gives at least \(2(d-\lfloor d/p\rfloor)+2n/p-2\ge2d+2\), since \(n\ge2d+1\). Connectivity for \(d=1\) is immediate.

For \(D=2d+1\ge5\), add a matching (one repeated endpoint if \(n\) is odd) to the same folded even-degree base. The preceding strict cut bound shows that it is enough to give each rank one new incident edge. The matching below keeps span at most \(D\); unlike ordinary antipodal chords, it does not jump across the whole rank interval.

Take \(n=2N\) first. Write the odd rank as \(2i+1\) and its even partner as \(2j+2\), \(0\le i,j<N\). A permissible nonbase edge has precisely
\[
 -d\le i-j\le d+1,\qquad d\le i+j\le2N-d-2.
\]
The first condition is the rank span, and the second follows because the cyclic distance is \(\min(i+j+1,2N-i-j-1)\). Use the following bijections of \(i\) to \(j\):

- If \(d+1\le N\le2d\), let \(l=N-d\). Translate the first \(l\) indices up by \(d\), the last \(l\) down by \(d\), and reflect the middle interval \([l,d-1]\) about its midpoint.
- If \(N=2d+1\), translate \(0,\dots,d\) up by \(d\), and the rest down by \(d+1\).
- If \(N\ge2d+2\), reverse each endpoint block of \(d+1\) indices and leave the middle fixed.

Each meets the two inequalities directly. For odd \(n=2N+1\), the same matching on the first \(2N\) ranks remains valid (the upper sum bound increases by one). Attach rank \(2N+1\) to the even rank with \(j=N-d-1\), giving exactly one vertex degree \(D+1\). All other degrees are \(D\), so the count is the minimum degree budget.

For \(D=3\), start with \(K_4\) or \(K_5\) minus the disjoint edges \(1\,5\) and \(2\,3\). Both have span at most three, minimal edge count, and the last rank has exactly the three preceding neighbors. Replace the last rank \(k\) by a triangle at ranks \(k,k+1,k+2\), reattaching its three original neighbors in order. This preserves span three and the last-rank invariant. It also preserves every cut: if the triangle is unsplit, contract it to recover an old cut. If split, two triangle edges cross, and there is an additional crossing among the original vertices or three attachments. Otherwise deleting the old endpoint would separate two nonempty groups of original vertices. A degree-three vertex cannot be a cut vertex in a 3-edge-connected graph, since each resulting component would require three attachments to it. This proves the induction, adding three reports at each two-rank extension.

## Fit the optimal bank into every nested layer

On the smallest nonsingleton layer use the lemma, costing \(\lceil Dn_1/2\rceil\). A singleton initial layer imposes no cut. For each later batch of \(k\) new ranks, the quotient contracting the preceding prefix to a root needs all its cuts of size at least \(D\). Counting degrees and using the cap of \(\binom{k}{2}\) new–new pairs give lower bounds \(\lceil D(k+1)/2\rceil\) and \(kD-\binom{k}{2}\). If \(k\le D\), put a clique on the batch and attach each new clock to the last \(D-k+1\) old ranks, with total cost \(kD-\binom{k}{2}\). A cut of \(j\) new vertices pays \(j(D+1-j)\ge D\), and no attachment exceeds span \(D\). If \(k\ge D\), apply the lemma on the last old rank followed by the \(k\) new ranks, using that actual old rank as the quotient root. It costs \(\lceil D(k+1)/2\rceil\), also optimally and with span at most \(D\). A cut that splits the old layer has already paid its \(D\) old edges. Induction proves the global optimum. Finally the last rank of the smallest nonsingleton layer has at most \(R\) potential simple neighbors in that prefix. This proves sharpness of \(R=D\).

## Exact finite replay

This tests the building block on every order through 15 and every feasible \(D\), including all 425,881 cuts up to complement. Together with the quotient argument the building block applies to arbitrarily long nested chains.

~~~js
function bank(n,D){
 const E=[],push=(i,j)=>E.push([i,j]);
 if(D===1){for(let i=1;i<n;i++)push(i,i+1);return E;}
 if(D===3){
  let k=n&1?5:4;
  for(let i=1;i<=k;i++)for(let j=i+1;j<=k;j++)if(k===4||!(i===1&&j===5)&&!(i===2&&j===3))push(i,j);
  while(k<n){for(let i=E.length-1;i>=0;i--)if(E[i].includes(k))E.splice(i,1);
   for(let j=0;j<3;j++)push(k-3+j,k+j);
   push(k,k+1);push(k,k+2);push(k+1,k+2);k+=2}
  return E;
 }
 const d=D>>1,A=[];for(let i=1;i<=n;i+=2)A.push(i);
 for(let i=n-(n&1);i>=2;i-=2)A.push(i);
 for(let i=0;i<n;i++)for(let j=1;j<=d;j++)push(A[i],A[(i+j)%n]);
 if(!(D&1))return E;
 const N=n>>1,l=N-d;
 for(let i=0;i<N;i++){
   let j=N<=2*d?(i<l?i+d:i>=d?i-d:N-1-i)
    :N===2*d+1?(i<=d?i+d:i-d-1)
    :i<=d?d-i:i>=N-d-1?2*N-d-2-i:i;
   push(2*i+1,2*j+2);
 }
 if(n&1)push(n,2*(N-d-1)+2);
 return E;
}
let checks=0;
for(let n=2;n<=15;n++)for(let D=1;D<n;D++){
 const E=bank(n,D);
 if(E.length!==(D===1?n-1:Math.ceil(n*D/2))||
    new Set(E.map(x=>x.slice().sort((a,b)=>a-b).join())).size!==E.length||
    E.some(([i,j])=>Math.abs(i-j)>D))throw Error("bank");
 for(let i=1;i<2**(n-1);i++){
  if(E.filter(([u,v])=>((i>>(u-1))^(i>>(v-1)))&1).length<D)throw Error("cut");
  checks++;
 }
}
if(checks!==425881)throw Error("case count");
~~~