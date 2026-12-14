# Every proper driver projection can agree while the apex laws are disjoint

The [two-driver prime phantom](https://github.com/eliottcassidy2000/math/blob/f08b59771726d2f2191647195b3e0834bfbe4e74/research/gilbreath_changing_driver_joint_register_and_actual_prime_phantoms_20261214.md) keeps exact marginals and every comparison sign, but loses a joint address. There is a sharp higher-order version, including an eight-window example on actual consecutive primes: **every proper driver projection agrees as a multiset**, all residues and signs in the folded triangle agree, yet the two apex laws have disjoint support and opposite next modular bit.

## A parity trade in all d drivers

Fix d≥2 and take positive base drivers a_j, an integer step M≥2, and the common seed x>Σa_j+dM. The d driver entries are b_j=a_j+M ε_j with ε_j∈{0,1}. A genuine positive half-gap right tape with exactly these drivers is
`g_i=Σ_(j≤i) binom(i,j)b_j.`
All its interior signed comparisons are positive: its iterated ordinary forward differences are sums of positive b_j. The left comparisons are strictly falling because x exceeds every partial sum of the b_j. No sign or zero issue depends on ε. Modulo M the full top half-gap tape is fixed (and so all folded rows are fixed); the absolute prime-label residues mod 2M can also be fixed by a common translated starting residue.

Split the 2^d charts into even- and odd-weight banks. For any proper coordinate set J, the projected drivers have exactly the same counts in both: one missing bit can be flipped, exchanging the banks with every visible entry unchanged. But on the common signed branch the apex is C−M|ε| with C=x−Σa_j. Its residues modulo 2M are C and C−M in the two banks. Their supports are disjoint as integer heights as well. The kth raw apex moments agree for k<d; the difference of their unnormalized dth moments equals d! M^d by the dth finite difference of (C−Mt)^d. Hence even observing both all proper driver marginals and all lower apex moments does not distinguish the next bit.

Each bank has 2^(d−1) charts, the smallest possible number for this kind of *exact all-proper-marginal trade* on any driver alphabets with integer multiplicity. Indeed the signed discrepancy tensor has every coordinate-deletion sum zero. In dimension one any nonzero such tensor has positive mass at least one. In dimension d, every slice along the last coordinate inherits all d−1 zero-sum requirements in its other coordinates. At least two slices are nonzero since summing the slices gives zero. Induction then gives positive mass at least 2·2^(d−2). Common charts can be canceled first. Thus the binary parity cube attains the lower bound, not merely the chosen apex separation.

## An actual depth-three prime trade

The replay below gives eight five-prime windows, each consisting of consecutive primes. Their initial left half-gap is x=15, and their driver cube is (1,1,3)+3ε. Their label residues agree positionwise mod 6, so every triangle row agrees mod 3; every comparison sign also agrees. The even bank's apex multiset is {10,4,4,4}, while the odd bank's is {7,7,7,1}. All one- and two-driver marginal multisets are equal, as are the mean and second moment of the apex. Modulo 6 the first bank always reads 4 and the second always 1. The difference in the third raw sums is 162=3!·3³.

The theorem about depths d is for integer tapes; full arbitrary-depth prime realization would require additional input. The separation is an identifiability obstruction, not a bound on the runs or the anchored Gilbreath wall. The just-sufficient joint mark in this construction is the parity of the normalized driver increments, or equivalently the sum of the drivers modulo 2M.

```js
const E=[[3605711,3605741,3605743,3605747,3605759],[2646041,2646071,2646079,2646089,2646107],[2743901,2743931,2743933,2743943,2743967],[3614003,3614033,3614041,3614057,3614087],[3418997,3419027,3419029,3419033,3419051],[1431929,1431959,1431967,1431977,1432001],[3435251,3435281,3435283,3435293,3435323],[2085569,2085599,2085607,2085623,2085659]],sums=[Array(4).fill(0),Array(4).fill(0)],groups=[[],[]];
const prime=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;};
const pc=n=>n.toString(2).split("1").length-1;
let reference=null;
for(let t=0;t<E.length;t++){
 const P=E[t],actual=[];for(let j=P[0];j<=P.at(-1);j++)if(prime(j))actual.push(j);
 if(String(actual)!==String(P)||P.some((v,i)=>(v-E[0][i])%6))throw Error("prime window");
 const g=P.slice(1).map((v,i)=>(v-P[i])/2);if(g[0]!==15)throw Error("seed");
 let row=g.slice(1),b=[];while(row.length){b.push(row[0]);row=row.slice(1).map((v,i)=>v-row[i]);}
 if(b.some((v,j)=>v!==[1,1,3][j]+3*(t>>j&1)))throw Error("driver cube");
 let x=g,trace=[];
 while(x.length>1){const a=x.slice(1).map((v,i)=>v-x[i]);trace.push(a.map(Math.sign).join());x=a.map(Math.abs);}
 if(reference&&String(trace)!==String(reference))throw Error("comparison signs");reference=trace;
 const k=pc(t)%2,w=x[0];if(w!==10-3*pc(t)||w%6!==(k?1:4))throw Error("apex");
 groups[k].push(b);for(let j=0;j<=3;j++)sums[k][j]+=w**j;
}
for(let j=0;j<3;j++)if(groups[0].map(x=>x.filter((v,i)=>i!==j).join()).sort().join("|")!==groups[1].map(x=>x.filter((v,i)=>i!==j).join()).sort().join("|"))throw Error("marginals");
if(sums[0].map((x,i)=>x-sums[1][i]).join()!=="0,0,0,162")throw Error("moments");
```
