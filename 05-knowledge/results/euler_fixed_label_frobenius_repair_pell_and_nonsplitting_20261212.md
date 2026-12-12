# The fixed-label carry distance is Pell, and every born carry cycle keeps lifting

The same clock can be compared with arbitrary relabeling, a tower of prefix-preserving relabelings, or its **original marked digits**. Here are exact formulas for the third comparison, including rank and the whole cycle census of the relative permutation.

For an odd prime p use balanced digits between −(p−1)/2 and (p−1)/2. On r digits let U_e(x)=(p+1)x+e mod p^r, with e one balanced digit, and let V_e be digitwise x+px+e (sum without carries). Both are permutations. Put R_e=V_e^−1 U_e; then Hamming distance of U_e,V_e is p^r minus the fixed count of R_e, and the rank of their one-hot binary-matrix difference over **any field** is p^r minus its cycle count. The latter follows since the fixed vector subspace of a permutation matrix consists of vectors constant on cycles, regardless of characteristic.

## The all-prime lifting theorem

Every cycle of R_e is either fixed or has prime-power length. More strongly, a fixed site may create a p-cycle in its first nonzero carry, and **once a cycle is born, every further lift is one cycle of p times the length**. No nontrivial cycle ever splits. This is about the relative integer/field carry clock, not about iterates of the Collatz map itself.

Let d_i be the input digits, d_(-1)=e, and c_i the integer carry out of column i when adding d_i+d_(i−1)+c_(i−1), starting c_(-1)=0. If b_i are the output digits of R_e, reduction mod p gives
```
    b_i + b_(i−1) = d_i + d_(i−1) + c_(i−1)  (mod p),
    b_(-1)=d_(-1)=e.
```
Consequently the next unresolved digit is translated on each lower orbit by the sum of its last outgoing integer carries: the other term sums to zero since b permutes that orbit.

If a cycle on h digits has just been obtained as the full p-sheet lift of its (h−1)-digit image, each lower word occurs along it with all p choices of its last digit. With lower word fixed, summing the carry across these p input digits gives d_(h−2)+c_(h−2): the sum of the digit representatives before translation and their translated balanced residues are both zero. Thus the next lift displacement is the previous nonzero displacement plus the sum of d_(h−2) over the lower orbit. If that lower orbit is nonfixed, its last trit was also a full lift, so the additional sum vanishes. At birth the lower orbit is fixed; all prior carries are zero and the first nonzero carry has the same sign as its source digit d_(h−2). Their sum has nonzero magnitude at most (p+1)/2<p, so it cannot vanish mod p. This starts the induction and proves the all-depth nonsplitting assertion.

Writing f_r for the fixed count, at level j≥2 exactly f_(j−1)−f_j/p new p-cycles are born. At level r≥j their lengths are p^(r−j+1), with no multiplicity change. Hence the total cycle count is
```
    C_r = ((p−1)/p) Σ_(j=1)^r f_j + f_1/p.
```

## Why p=3 gives Pell, and the three prices at 27

Let P_0=0,P_1=1 and P_(r+2)=2P_(r+1)+P_r. A word is fixed iff no carry appears before the final column (its outgoing carry is discarded). In balanced ternary the first r−1 digits cannot contain adjacent ++ or −−. With e=0 their first digit is unrestricted, and with e=1 it cannot be +. The last digit is always free. The three-symbol transfer matrix has symmetric recurrence f_(r+2)=2f_(r+1)+f_r, for either boundary initial condition; antisymmetric components disappear in the total. Thus
```
    f_r(e=0) = 3(P_r+P_(r−1)),  C_r(e=0) = P_(r+1)+2P_r+P_(r−1)−1;
    f_r(e=1) = 3P_r,            C_r(e=1) = P_(r+1)+P_r.
```
The same e=1 formulas hold at e=−1 by reflecting all digits. At 27 the linear comparison has 21 fixed points and two 3-cycles, yielding 6 edits and rank 4. The affine comparison has 15 fixed points, one 3-cycle and one 9-cycle, yielding **12 edits and rank 10**. For the latter the best successive-prefix relabeling needs nine edits [by Gauss](https://github.com/eliottcassidy2000/math/blob/84080c06c138967aac08012ca914a718bc0a6dc0/05-knowledge/results/gauss_frobenius_ordered_prefix_repair_all_depths_20261212.md), and unrestricted relabeling needs only three edits and rank two [by Shannon's transport theorem](https://github.com/eliottcassidy2000/math/blob/25abae222ff4cae26ff9aebacfdb9ee00aac5291/05-knowledge/results/shannon_cycle_transport_exact_hamming_and_rank_clock_distances_20261212.md). For 3^9 addresses in the original mark the linear comparison instead costs 15,504 edits and rank 14,928; unrestricted relabeling costs 2,188 edits and rank 2,176.

At r=3^j the digitwise clocks are the marked Frobenius linearization and its affine counterpart from the [Collatz–Frobenius dictionary](./euler_27_collatz_frobenius_carry_moore_elliptic_20261212.md). The digitwise comparison is defined for the intermediate r too, irrespective of whether a field Frobenius realizes it. In particular the Frobenius itself is not what grows the relative carry clocks: it is restoring the integral divided cross term.

## Exact replay

```js
function check(p,r,e){
 const n=p**r,m=(p-1)/2,mod=(x,k)=>(x%k+k)%k,bal=x=>mod(x+m,p)-m;
 function V(x){let prev=e,z=0,place=1;for(let i=0;i<r;i++){const a=bal(x);x=(x-a)/p;z+=place*bal(a+prev);prev=a;place*=p;}return mod(z,n);}
 const inv=new Int32Array(n);
 for(let x=0;x<n;x++)inv[V(x)]=x;
 const seen=new Uint8Array(n),hist={};
 for(let x=0;x<n;x++)if(!seen[x]){
  let t=x,k=0;while(!seen[t]){seen[t]=1;k++;t=inv[mod((p+1)*t+e,n)];}
  hist[k]=(hist[k]??0)+1;
 }
 return hist;
}
for(const p of [3,5,7])for(const e of [0,1,(p-1)/2]){
 let last={1:p}, cap=p===3?11:p===5?6:5;
 for(let r=2;r<=cap;r++){
  const h=check(p,r,e);
  if((h[p]??0)!==(last[1]-(h[1]??0)/p))throw Error("birth");
  for(const [k,v] of Object.entries(last))if(+k>1&&h[p*k]!==v)throw Error("split");
  if(p===3){
    let P=[0,1];while(P.length<=r+1)P.push(2*P.at(-1)+P.at(-2));
    const f=3*(P[r]+(e===0?P[r-1]:0)), C=e===0?P[r+1]+2*P[r]+P[r-1]-1:P[r+1]+P[r];
    if(h[1]!==f||Object.values(h).reduce((s,z)=>s+z,0)!==C)throw Error("Pell");
  }
  last=h;
 }
}
```
