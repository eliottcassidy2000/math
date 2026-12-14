# The full-wheel entropy is a wheel limit; the 21-position palette is locally stable

Call a finite cold sign word admissible if starting labels can be chosen so it passes every prime wheel. This is *not* occurrence on consecutive primes. For a finite prime cutoff $Q$, let $a_Q(n)$ count distinct length-$n$ sign words on that wheel, not labeled paths with a prescribed starting state. Let $a(n)$ count the all-prime admissible words.

**Entropy limit.** The all-prime growth base exists and equals the decreasing limit of the spectral radii of the finite-wheel transfer matrices. In particular there is no gap caused solely by requiring all wheels after taking large word length. There can still be a gap to actual consecutive-prime words, or between the best known bounded correction alphabet and the all-prime language.

For fixed $n$ the only wheels that can be filled by the $n+2$ labels have $p\le n+2$, so $a(n)=\inf_Q a_Q(n)$. Conversely, choose initial label and gap residues at those primes. CRT combines them; choosing a sufficiently large positive even first gap with those residues makes every full gap positive while retaining all signed changes. Every larger prime automatically has a missing residue. The fixed-word equivalence is therefore literal.

Both $a_Q$ and $a$ are submultiplicative by prefix and suffix restriction. By subadditivity of logarithms, the all-prime logarithmic growth is $\inf_n \log a(n)/n$. Both operations below are infima, so
$$
\inf_n\frac{\log a(n)}n=\inf_Q\inf_n\frac{\log a_Q(n)}n.
$$
At fixed $Q$ the signed graph is deterministic once the start is marked. A word appears on at most as many paths as there are states, a constant independent of $n$; hence the finite-wheel word base is the matrix spectral radius. Separately, an infinite sign sequence all of whose finite prefixes are admissible has one compatible *profinite* initial pair: in the product of the finite unit-pair spaces, the nonempty prefix conditions are nested compact sets. That pair is not an ordinary positive-gap realization, and this is not absolute shtuka descent.

**Local stability.** The [Hardy–Lagrange 21-position palette](https://github.com/eliottcassidy2000/math/blob/1bbd9196de5cd9f761f59a302effd8757adcf4f9/research/gilbreath_all_wheel_entropy_exact_first_return_1217975_20261214.md), with positions from 6 to 55, has exactly one branching recurrent component, of size 56. No all-prime-admissible superset with up to three new integer positions, *anywhere on the line*, changes that component or adds a new branching recurrent component. Thus adding three defect cells at fixed old positions cannot improve its exponential base. This is not an optimality claim over unrelated palettes or substitutions.

To turn the unbounded address check into a finite one, note that a closed orbit on a palette of $s$ positions has velocities at most $s-1$ in absolute value. Following a velocity of magnitude $v$ until it first reaches zero uses at least $v$ strictly monotone edges, since velocity changes by one per step. A recurrent component touching the old palette has a connected graph of positions (forget the orientation). Every added position it uses can therefore reach the old palette along a simple path of at most three new positions, with each hop at most 23. Hence all such positions lie in $[6-69,55+69]=[-63,124]$. If an enlarged palette has outside positions, discard them for checking any component that touches the old palette; removing labels preserves wheel admissibility and cannot change that component. A component using only added positions has at most three positions, velocities at most 2, and after translation its connected support is within $[0,4]$. Those small cases have no branching recurrent component.

This bounds the exact census: 51 individual additions in range preserve admissibility, and 21,505 distinct nonempty additions of size at most three do so. Checking the strongly connected parts leaves precisely the same old branching component; the only new cyclic components in range are 12 deterministic four-cycles. Infinite sequences in finite transient pieces do not raise a spectral radius. This does not forbid new transient words or isolated simple cycles.

**Numerics with an exact check.** Integer sub- and super-eigenvectors enclose the old core's base between 1.217977 and 1.217978, with neither rounding nor extrapolation of one return count needed. The lower bound also applies to all-wheel finite words by the existing primorial lift, while the [current finite-wheel upper](https://github.com/eliottcassidy2000/math/blob/deae40c54336f82e2c48aaebe9594b39d7a1551f/research/gilbreath_cold_sign_wheel_integer_weights_20261214.md) is 1.229672. The two are numerically distinct because one fixed palette does not yet exhaust the all-wheel limit.

```js

const H=[6,7,9,10,12,16,21,25,27,30,34,37,39,40,42,45,49,51,52,54,55];
const P=[3,5,7,11,13,17,19,23];
const admit=C=>!P.some(q=>q<=C.length&&new Set(C.map(x=>(x%q+q)%q)).size===q);
function components(C){
 const n=C.length,M=new Map(C.map((x,i)=>[x,i])),A=[],R=Array.from({length:n*n},()=>[]);
 for(const a of C)for(const b of C){
  const u=M.get(a)*n+M.get(b),V=[2*b-a+1,2*b-a-1].filter(c=>M.has(c)).map(c=>M.get(b)*n+M.get(c));A[u]=V;
  for(const v of V)R[v].push(u);
 }
 const seen=new Uint8Array(A.length),stack=[],done=new Uint8Array(A.length);
 function dfs(v){if(seen[v])return;seen[v]=1;for(const w of A[v])dfs(w);stack.push(v);}
 for(let v=0;v<A.length;v++)dfs(v);
 const cyc=[];
 while(stack.length){
  const u=stack.pop();if(done[u])continue;const Q=[u];done[u]=1;
  for(const v of Q)for(const w of R[v])if(!done[w]){done[w]=1;Q.push(w);}
  if(Q.length<2 && !A[u].includes(u))continue;
  const V=new Set(Q), edges=Q.map(v=>A[v].filter(w=>V.has(w)).length);
  const names=Q.map(v=>[C[Math.floor(v/n)],C[v%n]]).map(v=>v.join(',')).sort().join('|');
  const usesNew=Q.some(v=>!H.includes(C[Math.floor(v/n)])||!H.includes(C[v%n]));
  cyc.push({count:Q.length,branch:edges.some(d=>d>1),names,usesNew});
 }
 return cyc;
}

const O=components(H);
if(O.length!==1||O[0].count!==56||!O[0].branch)throw Error("old core");
const L=Array.from({length:188},(_,i)=>i-63).filter(x=>!H.includes(x)&&admit([...H,x]));
let total=0;const fresh=new Set;
function walk(i,T){
 if(T.length){
  const C=[...H,...T].sort((a,b)=>a-b);if(!admit(C))return;
  total++;const Y=components(C),J=Y.filter(c=>c.branch);
  if(J.length!==1||J[0].names!==O[0].names)throw Error("new branching");
  for(const c of Y)if(c.usesNew){if(c.count!==4||c.branch)throw Error("not a four-cycle");fresh.add(c.names);}
 }
 if(T.length===3)return;
 for(;i<L.length;i++)walk(i+1,[...T,L[i]]);
}
walk(0,[]);
if(L.length!==51||total!==21505||fresh.size!==12)throw Error("census");
for(let i=1;i<=4;i++)for(let j=i+1;j<=4;j++){
 const C=[0,i,j];if(admit(C)&&components(C).some(c=>c.branch))throw Error("three-cell core");
}
const n=H.length,idx=new Map(H.map((v,i)=>[v,i])),S=idx.get(54)*n+idx.get(55);
const A=H.flatMap(a=>H.map(b=>[-1,1].map(s=>idx.get(2*b-a+s)).filter(i=>i!==undefined).map(i=>idx.get(b)*n+i)));
const R=A.map(()=>[]);A.forEach((e,u)=>e.forEach(v=>R[v].push(u)));
const reach=E=>{const Q=[S],V=new Set(Q);for(const i of Q)for(const j of E[i])if(!V.has(j)){V.add(j);Q.push(j);}return V;};
const rev=reach(R),U=[...reach(A)].filter(i=>rev.has(i)).sort((a,b)=>a-b);
for(const [p,upper,expected] of [[1217977,false,435],[1217978,true,2298]]){
 const w=Array(n*n).fill(0n);for(const i of U)w[i]=1000000000n;
 let it=0;
 for(;it<3000;it++){
  let changes=0;
  for(const i of U){
   const a=A[i].reduce((s,j)=>s+w[j],0n)*1000000n,b=BigInt(p);
   const next=upper?(a+b-1n)/b:a/b;
   if(upper?next>w[i]:next<w[i]){w[i]=next;changes++;}
  }
  if(!changes)break;
 }
 if(it!==expected||U.length!==56||U.some(i=>w[i]<=0n))throw Error("weight discovery");
 for(const i of U){
  const a=A[i].reduce((s,j)=>s+w[j],0n)*1000000n, b=w[i]*BigInt(p);
  if(upper?a>b:a<b)throw Error("integer certificate");
 }
}

```
