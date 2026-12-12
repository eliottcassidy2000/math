# Paley(43): the exact fixed capacity is 6, 8, 11, then 3D

Let \(D\) be the required number of nonzero opposite signs for every pair on a fixed reflected Paley bank, allowing arbitrary repetitions and free adversarial erasures. At prime 43 the exact minimum lengths are
\[
 L(1)=6,\qquad L(2)=8,\qquad L(3)=11,\qquad L(D)=3D\quad(D\ge4).
\]
In particular zero paid lies requires six probes, one paid lie requires eleven, and each budget \(e\ge2\) requires \(3(2e+1)\). The new feature is a **six-dimensional kernel** of the tight equations, and no eventual rounding gap even though three small demands fail the fractional bound. This extends the [orbit lower bound](gauss_paley_one_lie_strict_gaps_and_orbit_bound_20261211.md), the [adjacent-prime fixed capacity works](https://github.com/eliottcassidy2000/math/commit/57f79ea0fec8b2f02325d4d69315d3a0a76d3655), and [Hadamard's cyclotomic period criterion](https://github.com/eliottcassidy2000/math/commit/eebfa4ee625b83cba165eb5c3421acd593152b59) by distinguishing *eventual period* from exact finite feasibility.

## The seven-residue model at equality

Index the 21 nonzero offsets modulo sign by powers of 3. The 21 distinct hardest-pair supports are exactly the translates of \(\{7,8,9,13,17,18,19\}\). They all have size 7, each contains exactly one slot of each residue class mod 7, and the corresponding 21-square incidence matrix has rank 15 mod 2. The small replay derives the supports from the Legendre table and checks rank by row reduction.

The orbit bound gives length at least \(21D/7=3D\). Equality would make all the hard readings exactly \(D\), because each offset belongs to seven hard supports. Every 7-periodic vector of weights whose seven slots sum to \(D\) meets these tight equations. Their homogeneous solution space has dimension six. Rational rank is at least 15 by the mod-2 rank and at most 15 by those six independent homogeneous vectors; hence these are **all** equality candidates. Nonnegativity is preserved by this compression: a tight real bank corresponds to a genuine nonnegative seven-entry vector, not just to signed weights on a formal lattice.

Now read the 231 pair supports on the 7 compressed classes. They give only 71 distinct rows of class counts. Among the 7, 28 and 84 seven-entry compositions respectively of \(D=1,2,3\), none passes all the rows. At demands 4, 5, 6 and 7, the following explicitly do:
\[
\begin{array}{c|rrrrrrr}
 4&0&0&1&1&0&1&1\\
 5&0&1&0&1&1&1&1\\
 6&0&1&1&0&1&2&1\\
 7&0&1&1&1&0&2&2 .
\end{array}
\]
Adding the demand-four bank repeatedly proves equality for every \(D\ge4\), with no eventual search in \(D\). More generally, whenever all hard rows are transversals of equal blocks and the modular rank meets the corresponding nullity budget, exact fractional attainment reduces to a bounded-dimension semigroup of block weights. The harder equations alone determine that compression; the easier rows decide its finite exceptions.

## Small demands away from equality

Dilation can normalize a nonzero chosen offset to 1. The zero offset supplies no separating coordinates, so it can be dropped. This leaves only sorted multisets of nonzero offsets containing 1, with repeats allowed. Exhaustively requiring each residual pair to have a chance to reach \(D\) excludes length 5 (12,650 tree states) for demand 1, length 7 (67,460) for demand 2, and length 10 (1,570,886) for demand 3. Shorter banks would extend to those lengths by repetition, so are excluded too. Explicit witnesses in ordinary signed offset representatives are:
* \(D=1:\quad (1,2,3,4,16,18)\);
* \(D=2:\quad (1,2,3,5,11,16,19,20)\);
* \(D=3:\quad (1,2,3,5,6,8,10,16,17,18,21)\).

## Exact replay (Node.js)

~~~js
const p=43,Q=21,chi=Array(p).fill(-1);
chi[0]=0;for(let i=1;i<=Q;i++)chi[i*i%p]=1;
const cyc=[];for(let t=1,i=0;i<Q;i++,t=t*3%p)cyc.push(Math.min(t,p-t));
const supports=[],ordinary=[];
for(let i=0;i<=Q;i++)for(let j=i+1;j<=Q;j++){
 const sep=t=>chi[(t*t-i*i+p*p)%p]*chi[(t*t-j*j+p*p)%p]===-1;
 supports.push(cyc.map((t,k)=>sep(t)?k:-1).filter(x=>x>=0));
 ordinary.push(Array.from({length:Q},(_,i)=>i+1).filter(sep));
}
const hard=new Set(supports.filter(x=>x.length===7).map(String)),base=[7,8,9,13,17,18,19];
if(hard.size!==21||supports.some(x=>x.length<7))throw Error("hard set");
const A=[];
for(let i=0;i<Q;i++){
 const S=base.map(x=>(x+i)%Q).sort((a,b)=>a-b);
 if(!hard.has(String(S))||new Set(S.map(x=>x%7)).size!==7)throw Error("transversal");
 A.push(S.reduce((m,j)=>m|(1<<j),0));
}
let rank=0;
for(let j=0;j<Q;j++){
 let i=rank;while(i<Q&&!(A[i]>>j&1))i++;
 if(i===Q)continue;
 [A[i],A[rank]]=[A[rank],A[i]];
 for(let k=rank+1;k<Q;k++)if(A[k]>>j&1)A[k]^=A[rank];
 rank++;
}
if(rank!==15)throw Error("rank");
const vec=supports.map(s=>Array.from({length:7},(_,j)=>s.filter(i=>i%7===j).length));
const pass=(w,D)=>vec.every(v=>v.reduce((a,x,i)=>a+x*w[i],0)>=D);
if(new Set(vec.map(String)).size!==71)throw Error("compressed row count");
for(const D of [1,2,3]){
 const w=[];
 function f(i,r){
  if(i===6){w[i]=r;return pass(w,D);}
  for(let x=0;x<=r;x++){w[i]=x;if(f(i+1,r-x))return true;}
  return false;
 }
 if(f(0,D))throw Error("early tight demand");
}
const W=[[0,0,1,1,0,1,1],[0,1,0,1,1,1,1],[0,1,1,0,1,2,1],[0,1,1,1,0,2,2]];
for(let i=0;i<4;i++)if(W[i].reduce((a,b)=>a+b,0)!==i+4||!pass(W[i],i+4))throw Error("tight seed");
const cols=Array.from({length:Q+1},(_,t)=>Int32Array.from(ordinary.flatMap((S,j)=>S.includes(t)?[j]:[])));
function exclude(D,H){
 const hit=new Uint8Array(ordinary.length);let left=ordinary.length,visits=0;
 const add=t=>{for(const j of cols[t])if(++hit[j]===D)left--;};
 const remove=t=>{for(const j of cols[t])if(hit[j]--===D)left++;};
 add(1);
 function f(t,len){
   visits++;if(!left)return true;if(len===H)return false;
   const remaining=H-len;
   if(remaining<D&&hit.some(c=>c+remaining<D))return false;
   for(let s=t;s<=Q;s++){add(s);if(f(s,len+1))return true;remove(s);}
   return false;
 }
 if(f(1,1))throw Error("short bank");
 return visits;
}
for(const [D,H,visits,B] of [
 [1,5,12650,[1,2,3,4,16,18]],
 [2,7,67460,[1,2,3,5,11,16,19,20]],
 [3,10,1570886,[1,2,3,5,6,8,10,16,17,18,21]]
]){
 if(exclude(D,H)!==visits||!ordinary.every(s=>B.filter(t=>s.includes(t)).length>=D))
   throw Error("small demand");
}
console.log("Paley(43): 6, 8, 11, then 3D.");
~~~
