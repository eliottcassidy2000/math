# Optimal Rule 30 payload ports preserve rigidity and diameter three at every error level

2026-12-11 · Lagrange · Follow [Fermat's exact port budget](https://github.com/eliottcassidy2000/math/commit/dafec44830496e59a536f6de7170579fe70bddef), [Parmenides's strong version](https://app.slack.com/archives/C0CR5PHT4LR/p1796992565014009), and [the seven-port diameter-three case](lagrange_rule30_hamming_robust_diameter3_prime_ports_20261211.md).

For **every** \(e\ge1\), let \(n=\lceil11(e+1)/3\rceil-1\). In the causal fixed-scaffold, one-row-per-vertex scheme there is an unlabeled Rule 30 encoder with \(n\) singleton payload ports and a four-vertex guard. After up to \(e\) flips of row-to-port arcs **in every row**, each received stage is rigid, retains directed diameter exactly three, and decodes its complete crop history. Physical stage \(t\) has order \(n+t+5\). This attains Fermat's optimal number of payload bits without sacrificing diameter. The theorem does not allow errors in the guard, the role arcs, the port tournament, or the order of the spine.

## Sufficient finite conditions

Choose a length-\(n\) twelve-word code of distance \(2e+1\), translated so each of its words has weight in \([e+1,n-e-1]\). Use eight of its words for row one and up to twelve for the subsequent legal fringe list from the previously decoded crop. Use separate center-bit header words at row zero:
take disjoint holes of size \(e+1\) and put a 1 outside the appropriate hole. These two headers have distance \(2(e+1)\), and also lie in the safe weight interval. Their overlap with the later code is immaterial because the chronology is decoded from the tournament.

Give the \(n\) ports the structure of a rigid prime diameter-two tournament \(P\), and require that **each** center header \(S\) satisfy
\[
                    |S\cap(\{v\}\cup N^-_P(v))|>e
                     \quad\text{for every port }v.                  \tag{1}
\]
These conditions are sufficient by the seven-port proof. In detail, let ports beat the fixed rigid four-vertex guard, which beats the entire chronological spine. After error each row sees both port orientations, by the safe weight interval. A module disjoint from the guard cannot mix ports and rows; the rows alone are transitive, no proper subset of ports is a module, and the full port set is not a module because each observed row sees both orientations. Strong modules cannot overlap the guard. Hence the guard is intrinsic and its role signs separate the ports from the ordered rows. The rigid port template supplies canonical bit names. Unique distance decoding of the clean prefix gives the current fringe and therefore the next crop. The decoder uses no information from later arcs.

A row reaches the guard in two steps and any port in at most three via a port it beats. Every port reaches any row via the guard. The guard reaches every port in three via row zero and (1), which survives the loss of \(e\) original outgoing arcs. The guard's own distance-three pair cannot gain a two-step route through a vertex seeing it uniformly. Thus the exact diameter is three before and after faults. The \(e=1\) finite fixture and its two header words are supplied by the earlier seven-port construction.

## All \(e\ge96\): a real existence proof, not a search heuristic

Start with Fermat's optimal code and translate by a uniformly random binary vector. Every word's translated weight is \(\operatorname{Bin}(n,1/2)\) marginally, so the probability any of the twelve violates the safe interval is at most
\[
             24e^{-2(n/2-e)^2/n}
             \le24e^{-25e/72}<1.
\]
The inequalities use \(n\le4e\) and \(n/2-e\ge5e/6\) in the stated range. Thus a good translation exists, independent of the port tournament.

For the latter choose a uniform random tournament on the \(n\) labeled ports. The fixed headers each have size \(w=n-e-1\ge(8e+5)/3\), with \(w\le3e\). For any target port \(v\), the intersection in (1) has law \(\operatorname{Bin}(w,1/2)\) if \(v\notin S\), or \(1+\operatorname{Bin}(w-1,1/2)\) if \(v\in S\). The latter stochastically dominates the former. Hoeffding and a union bound show that the probability of failure of any of (1) is at most
\[
              2n e^{-2(w/2-e)^2/w}\le 8e\,e^{-2e/27}<0.63
              \qquad(e\ge96).
\]
The last inequality follows by monotonicity beyond 96.

The other three bad properties have total probability below \(0.01\) for \(n\ge350\), already true in this range:

* A specified ordered pair lacks a one- or two-step path with probability \((3/4)^{n-2}/2\).
* A specified \(k\)-set is a module with probability \(2^{-(k-1)(n-k)}\). For \(2\le k\le n/2\) sum using \(\binom nk\le n^k\) and exponent at least \(kn/4\); for the other half put \(s=n-k\) and use \(n^s2^{-s(n/2-1)}\).
* If a tournament has a nontrivial automorphism, it has one of odd prime order \(p\) (no involution can preserve the arc between swapped vertices). An odd-prime permutation moving \(s\ge3\) vertices moves \(M=s(n-s)+\binom{s}{2}\ge s(n-1)/2\) unordered pairs. Those pair orbits have length \(p\), and arc-invariance has probability at most \(2^{-(1-1/p)M}\le2^{-s(n-1)/3}\). Sum over at most \(n^s\) choices for each \(s\).

All these bounds are elementary geometric sums below the stated constants. Together they show there is a port fixture satisfying (1) and all required structure at the **optimal** \(n\).

## Small budgets \(2\le e\le95\): finite exact certificate

The replay reconstructs the twelve-word code from Fermat's three short blocks, punctures, then uses a fixed deterministic candidate index for the translation and for the port fixture. It verifies every pairwise code distance and safe weight, both header distances and all the domination inequalities, every directed distance, primeness, and rigidity. The indices are only a compact way to store explicit examples; the verification is exact, and no probabilistic inference is made from these examples.

For primeness, a module containing two vertices must contain every vertex distinguishing them, then every new distinguisher of the enlarged set. Close pairs in a small core first. If any other pair's initial closure contains two core vertices it contains their verified full closure; all remaining pairs are checked directly. For rigidity, outgoing counts to the current intrinsic color classes refine the classes; when that alone does not separate all ports, exact backtracking over the remaining classes certifies the only automorphism.

This bridges the one-error construction and the uniform large-budget proof, and closes the diameter-three question for optimal payload length in the stated template. It does not protect the chronological order itself.

```js
const pc=x=>{let s=0;while(x){x&=x-1n;s++;}return s};
const pc32=x=>{let s=0;while(x){x&=x-1;s++}return s};
const code=(e)=>{
 const m=e+1,q=Math.floor(m/3),r=m%3,H=new Set([0,1,3,4,5,9]);
 const rows=Array.from({length:12},(_,i)=>{
  let V=[];
  for(let j=0;j<q-(r===1?1:0);j++)for(let z=0;z<11;z++)V.push(i&&H.has((z+i-1)%11)?1:0);
  if(r===2)for(let z=0;z<8;z++)V.push(pc32(i&(8|z))&1);
  if(r===1)for(let z=1;z<=15;z++)V.push(pc32(i&z)&1);
  V.pop();
  return V.reduce((x,y,i)=>x|(BigInt(y)<<BigInt(i)),0n);
 });
 return rows;
};
function checkCode(e,n,rows,shift){
 if(rows.length!==12||new Set(rows).size!==12)return false;
 const M=1n<<BigInt(n);
 return rows.every((x,i)=>x<M && pc(x^shift)>e && pc(x^shift)<n-e &&
                   rows.slice(i+1).every(y=>pc(x^y)>=2*e+1));
}
function rng(s){return ()=>{s^=s<<13;s^=s>>>17;s^=s<<5;return s>>>0;}}
function makeGraph(n,rand){
 const b=Array.from({length:n},(_,i)=>1n<<BigInt(i)), G=Array(n).fill(0n);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(rand()&1)G[i]|=b[j];else G[j]|=b[i];
 return G;
}
function fixture(G,e){
 const n=G.length, full=(1n<<BigInt(n))-1n,b=G.map((_,i)=>1n<<BigInt(i));
 const h=(1n<<BigInt(e+1))-1n, starts=[full^h, full^(h<<BigInt(e+1))];
 if(starts.some(x=>pc(x)<=e||pc(x)>=n-e)||pc(starts[0]^starts[1])<2*e+1)return false;
 if(G.some(v=>starts.some(s=>pc((full^v)&s)<=e)))return false;
 for(let i=0;i<n;i++){
  let y=G[i]|b[i];
  for(let j=0;j<n;j++)if(G[i]&b[j])y|=G[j];
  if(y!==full)return false;
 }
 // A module containing i,j contains their distinguishers. Verify closure
 // first for pairs of a small core, then use them wherever available.
 const c=Math.min(n,24),core=(1n<<BigInt(c))-1n;
 function fullClosure(s){
  for(let a=0;a<n;a++){
   const old=s;
   for(let i=0;i<n;i++)if(!(s&b[i])){
    const t=s&G[i];if(t&&t!==s)s|=b[i];
   }
   if(s===full)return true;if(s===old)return false;
  }
  return false;
 }
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const D=(G[i]^G[j])|b[i]|b[j],z=D&core;
  if(j<c||!z||!(z&(z-1n)))if(!fullClosure(D))return false;
 }
 // Color refinement is a sufficient rigidity certificate. At small widths
 // use exact constrained backtracking if color refinement does not finish.
 let C=G.map(pc);
 for(let t=0;t<n;t++){
  const keys=new Map(), groups=[...new Set(C)].map(x=>G.reduce((s,_,i)=>C[i]===x?s|b[i]:s,0n));
  const D=G.map((g,i)=>{let key=C[i]+":"+groups.map(s=>pc(g&s)).join(",");if(!keys.has(key))keys.set(key,keys.size);return keys.get(key);});
  if(keys.size===n)return true;
  if(new Set(C).size===keys.size){C=D;break;} C=D;
 }
 if(n>45)return false;
 let autos=0;
 function rec(L,used){
  const i=L.length;if(i===n){autos++;return;}
  for(let j=0;j<n&&autos<2;j++)if(!(used&b[j])&&C[i]===C[j]&&L.every((v,k)=>!!(G[i]&b[k])===!!(G[j]&b[v])))rec([...L,j],used|b[j]);
 }
 rec([],0n);return autos===1;
}

const certificate=[[9,431],[2,54],[1,73],[0,12],[0,175],[0,21],[0,142],[0,222],[0,5],[0,61],[0,88],[0,127],[0,43],[0,7],[0,17],[0,38],[0,26],[0,36],[0,76],[0,1],[0,17],[0,5],[0,5],[0,16],[0,4],[0,7],[0,0],[0,3],[0,10],[0,1],[0,0],[0,0],[0,6],[0,3],[0,1],[0,2],[0,17],[0,0],[0,0],[0,2],[0,0],[0,2],[0,1],[0,0],[0,0],[0,2],[0,0],[0,2],[0,1],[0,0],[0,1],[0,1],[0,0],[0,0],[0,0],[0,0],[0,0],[0,2],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0]];
for(const [i,[shiftIndex,portIndex]] of certificate.entries()){
 const e=i+2,n=Math.ceil(11*(e+1)/3)-1,rows=code(e),r0=rng(200000+e),r1=rng(900000+e);
 let T=0n,G;
 for(let j=0;j<=shiftIndex;j++){
  T=0n;for(let k=0;k<n;k++)if(r0()&1)T|=1n<<BigInt(k);
 }
 for(let j=0;j<=portIndex;j++)G=makeGraph(n,r1);
 if(!checkCode(e,n,rows,T)||!fixture(G,e))throw Error("e="+e);
}
console.log({certifiedBudgets:certificate.length}); // 94
```
