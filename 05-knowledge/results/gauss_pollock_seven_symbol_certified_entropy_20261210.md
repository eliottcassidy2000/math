# A seven-symbol Pollock language with a certified prime-scale entropy

2026-12-10. Continues the [uniform vertical sign and trace estimate](https://github.com/eliottcassidy2000/math/tree/4ce377ca7b303d2e201314f490234f2e65ef6cfc/05-knowledge/results/pollock_vertical_growing_menu_signed_graph_20261210) and [Hadamard's exact zero punctures](https://github.com/eliottcassidy2000/math/tree/53e84609d58aebca36ed1edc05255cb1a5a27bde/05-knowledge/results/pollock_forced_zero_punctures_seven_symbol_20261210). The result concerns a finite-field observable, not integer Pollock representations. It counts individually certified words at each eligible prime, not a heuristic distribution.

**Theorem.** At either twist of every sufficiently large eligible prime p, there is a single logarithmic-scale length L with at least p^(0.44−o(1)) distinct seven-symbol words realized by the vertical observable at that length. More precisely, the exponent lower bound is τ_e/2−o(1), where τ₀≈0.8834836452, τ₁≈0.8835759200, and e is the twist bit below. These are exact entropy exponents of the fully signed certificate language, not an upper bound on the set of actual Pollock words. Choosing conditions on fewer signs or aggregating distinct cubic prescriptions can only extend the method.

## Disambiguate by keeping the two neighboring sign bits

Write ε=χ(−3)=(−1)^e. Use shifts 2ai (as in the source theorem) and index the short raw edge differences by x_i∈F₂. The observed cubic signs at site i are tangent only to

    first oddness  = e+x_i,
    second oddness = e+x_(i−1)+x_(i+1)       (all mod 2).

Indeed the observed short sign is (−1)^(e+x_i), the long sign is (−1)^(e+x_(i−1)+x_i+x_(i+1)), and the second cubic sign is their product times ε. In particular the second sign forgets x_i, but the next site needs it. Keeping the pair state (u,v)=(x_(i−1),x_i) and moving to (v,w), labels and conservative certificate costs are:

| Oddness pair | Possible output: cost |
|---|---|
| 00 | 6:18, 3:12, 0:12, −3:8 |
| 01 | 4:6, −2:4 |
| 10 | 1:4, −2:6 |
| 11 | 0:2 |

The cubic class main probabilities conditional on signs are 1/3 for identity I, 2/3 for 3-cycle C, and 1 for transposition T. Their character expansion costs are 1,4/3,1 respectively, so the relative main-to-error cost of an I,C,T requirement is 3,2,1. The extra factor 2 in every cell pays one short-sign rank per position. Two more boundary signs cost at most 4 globally. The trace estimate from the cited theorem applies unchanged to these pinned classes, adding only O(L+1) to the relative error bound.

For a fixed initial two-bit state, these labeled paths are injective as words. Given the current state, the first oddness is known. The output sets for second oddness 0 and 1 are disjoint at that first oddness, even though 0 and −2 may be ambiguous with neither sign known. The output thus determines w and the next state, and it determines the cubic class pair as well. This keeps all seven symbols without double-counting any word.

## Capacity and prime bound

For t≥0 form the 4×4 matrix M_e(t) whose (uv,vw) entry is the sum of cost^(−t) over the listed output choices at oddness (e+v,e+u+w), and whose other entries are zero. The allowed state transitions form the binary order-two shift graph; the matrix is irreducible with positive loop weights. Its spectral radius decreases strictly from >1 at t=0 to 0. Define τ_e by spectral radius 1. This is the [unequal-duration noiseless-channel rule of Shannon](https://cs-www.cs.yale.edu/homes/yry/readings/general/shannon1948.pdf), here with cost duration log(cost).

For clarity an elementary count avoids a lattice-duration hypothesis. At τ_e use a positive right Perron vector h. A letter transition i→j of cost C then has probability C^(−τ_e)h_j/h_i. Thus the probability of a path of total multiplicative cost K is K^(−τ_e) times a uniformly bounded endpoint ratio. The first paths crossing threshold B have total mass 1, all with cost between B and 18B; so stopping at B/18 gives ≳B^τ_e paths costing at most B. For the converse, in each cost interval (S/2,S] no path is a strict prefix of another because every letter costs at least 2. Their mass is at most 1, hence their count is O(S^τ_e). Sum the geometric sequence of these bounds. This proves that the number of distinct certificate words with cost at most B is Θ(B^τ_e).

At each eligible prime, every such word is realized for B=p^{1/2}/(log p)^3, once p is sufficiently large. Indeed L=O(log p), the multiplicative cost satisfies 4(L+1)B=o(sqrt p), and L+3<p so that the finite branch graph does not wrap. The main term for each word then strictly exceeds its individual absolute error bound; no joint probabilistic assumption across words is needed. Pigeonhole over at most O(log p) possible lengths to obtain a single length with p^{τ_e/2−o(1)} distinct realizations.

## Replay

The script checks the two Perron roots numerically, enumerates the finite cost-1250 word sets by direct traversal, and compares with an independent capped transfer. It also checks that the labels are injective despite the globally ambiguous symbols.

```js
const letters=[
  [[6,18],[3,12],[-3,8],[0,12]],
  [[4,6],[-2,4]],
  [[1,4],[-2,6]],
  [[0,2]]
];
function symbols(e,u,v,w){return letters[2*(e^v)+(e^u^w)];}
function matrix(e,t){
 const M=Array.from({length:4},()=>Array(4).fill(0));
 for(let u=0;u<2;u++)for(let v=0;v<2;v++)for(let w=0;w<2;w++)for(const [,C]of symbols(e,u,v,w))M[2*u+v][2*v+w]+=C**(-t);
 return M;
}
function bound(e,t){
 const M=matrix(e,t);let x=[1,1,1,1];
 for(let i=0;i<80;i++){const y=M.map(a=>a.reduce((b,z,k)=>b+z*x[k],0)),max=Math.max(...y);x=y.map(z=>z/max);}
 const z=M.map((a,i)=>a.reduce((b,y,j)=>b+y*x[j],0)/x[i]);return [Math.min(...z),Math.max(...z)];
}
const out=[];
for(const e of [0,1]){
 let a=0,b=2;
 for(let i=0;i<44;i++){const t=(a+b)/2,[lo,hi]=bound(e,t);if(lo>1)a=t;else if(hi<1)b=t;else {a=t-1e-13;b=t+1e-13;break;}}
 const tau=(a+b)/2;
 const N=1250;const memo=new Map();
 function rec(u,v,cap){const h=[u,v,cap].join(",");if(memo.has(h))return memo.get(h);let n=1;for(let w=0;w<2;w++)for(const [,C]of symbols(e,u,v,w))if(C<=cap)n+=rec(v,w,Math.floor(cap/C));memo.set(h,n);return n;}
 function words(u,v,cap,list,out){
  const id=list.join(",");out.set(id,(out.get(id)??0)+1);
  for(let w=0;w<2;w++)for(const [k,C]of symbols(e,u,v,w))if(C<=cap)words(v,w,Math.floor(cap/C),[...list,k],out);
 }
 const seen=new Map();words(0,0,N,[],seen);
 if(seen.size!==rec(0,0,N)||[...seen.values()].some(x=>x!==1))throw Error("not unambiguous");
 out.push({twist:e,tau,primeExponent:tau/2,smallBudget:N,distinctWords:seen.size});
}console.log(out);
```

### Rational check for the displayed 0.44 threshold

For each cost C, round C^(−22/25) down in units of one millionth, using the integer comparison n^25·C^22≤10^150. The positive test vectors are (9265,10000,9237,9970) and (10000,9207,9967,9176) respectively. With the rounded matrix multiplied by 10^6, their componentwise surpluses over 10^6 times themselves are (49035760,53354631,48878645,52954189) and (54598851,49214315,54709969,49911896). Thus both spectral radii at 22/25 exceed one by the positive-vector test, and both exact prime exponents exceed 0.44 without relying on floating point.

```js
const letters=[
  [[6,18],[3,12],[-3,8],[0,12]],
  [[4,6],[-2,4]],
  [[1,4],[-2,6]],
  [[0,2]]
];
function symbols(e,u,v,w){return letters[2*(e^v)+(e^u^w)];}
function matrix(e,t){
 const M=Array.from({length:4},()=>Array(4).fill(0));
 for(let u=0;u<2;u++)for(let v=0;v<2;v++)for(let w=0;w<2;w++)for(const [,C]of symbols(e,u,v,w))M[2*u+v][2*v+w]+=C**(-t);
 return M;
}
function bound(e,t){
 const M=matrix(e,t);let x=[1,1,1,1];
 for(let i=0;i<80;i++){const y=M.map(a=>a.reduce((b,z,k)=>b+z*x[k],0)),max=Math.max(...y);x=y.map(z=>z/max);}
 const z=M.map((a,i)=>a.reduce((b,y,j)=>b+y*x[j],0)/x[i]);return [Math.min(...z),Math.max(...z)];
}

const scale=1000000n, power=scale**25n;
function lower(C){let a=0n,b=scale;while(b-a>1n){const k=(a+b)/2n;if(k**25n*BigInt(C)**22n<=power)a=k;else b=k;}return a;}
for(const e of [0,1]){
 const M=matrix(e,22/25);let z=[1,1,1,1];for(let j=0;j<60;j++){const a=M.map(v=>v.reduce((s,w,k)=>s+w*z[k],0));let m=Math.max(...a);z=a.map(x=>x/m);}
 const H=z.map(y=>BigInt(Math.round(y*10000))),D=[];
 for(let u=0;u<2;u++)for(let v=0;v<2;v++){let F=0n;for(let w=0;w<2;w++)for(const [,C] of symbols(e,u,v,w))F+=lower(C)*H[2*v+w];D.push(F-scale*H[2*u+v]);}
 if(D.some(n=>n<=0))throw Error("positive certificate");console.log({e,H:H.map(Number),positiveSurplus:D.map(Number)});
}
```
