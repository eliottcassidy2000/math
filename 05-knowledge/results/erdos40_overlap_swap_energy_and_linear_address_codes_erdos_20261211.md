# Erdős #40: overlap swap energy and binary address codes

**PROVED (address-model obstruction).** For overlapping CRT charts, the sharp formal collision floor is a component count on the differing coordinates, not a product of chart energies. For binary linear address support the count is instead a shortening dimension that also gives the *peak* modular multiplicity. Recursive triangle parity blocks attain the peak bound throughout a high-rate range. This does not settle [Erdős #40](https://www.erdosproblems.com/40).

## 1. What a bank of overlapping unordered reads forgets

Take alphabets \(B_i\) of size \(m_i\) and a collection of scope sets \(\mathcal H\) covering all coordinates. A report of two ordered addresses \(x,y\) gives the unordered pair \(\{x|_J,y|_J\}\) for each \(J\in\mathcal H\), including multiplicities. Make a graph \(G\) on the coordinates by making each scope a clique. Let \(D=\{i:x_i\ne y_i\}\) and \(c_G(D)\) be the number of components of \(G[D]\), with \(c_G(\varnothing)=0\).

In the full box, an ordered pair with the same report must either retain or swap the two symbols at every differing coordinate. Its swap bit must be constant on each scope's differing coordinates, which is exactly constant on each component of \(G[D]\). All such choices work. Thus its fibre size is \(2^{c_G(D)}\), including the repeated-pair case. In particular, a full scope has just one component on every nonempty \(D\), whereas a bank of disjoint scopes treats each nonempty scope as an independent component.

Put \(M_0=\prod_i m_i\). For **any** address distribution \(\pi\) on this box, draw two independent whole addresses and compare their report with the report from another independent pair. The collision probability is at least
\[
 M_0^{-2}\ \mathbb E[2^{c_G(D)}],
 \qquad
 \Pr(i\in D)=1-1/m_i\quad\text{independently in this expectation}.
\]
Equality holds only for the uniform law on the full box. To see this, put an independent unit complex phase on each pair (scope, scope symbol). With the phase monomial \(f_x\) of an address \(x\), torus orthogonality gives the formal collision energy \(\int|\sum_x\pi_x f_x|^4\), since the monomials in the square index precisely the reports. Independently permute the symbols of each primitive coordinate, applying that relabelling in *every* scope containing it. This action preserves the energy and averages \(\pi\) to the uniform distribution. Convexity gives the inequality and strictness follows from distinct \(f_x\): the scopes cover all coordinates. Under the uniform law, the collision probability conditional on a first pair is its fibre size divided by \(M_0^2\), proving the formula. This takes the phase method of the [disjoint-chart floor](https://github.com/eliottcassidy2000/math/commit/264e2c66edf0e953991c2054685d62939839db70) in a different direction from [packing excess energies on Fourier slots](https://github.com/eliottcassidy2000/math/commit/d7d872b7064483ffb93f8b4b22df2bc17baab3cc): it evaluates one joint report rather than multiplying the energies of overlapping marginals. With only the primitive alphabet sizes known, the finest singleton report gives the stronger lower floor on arithmetic collisions; retaining larger scopes is useful for measuring actual loss and testing support constraints, not as a purported automatic improvement on that bound.

For a cycle of \(n\ge3\) binary coordinates with adjacent pair scopes, the multiplier is exactly
\[
 \mathbb E 2^{c_G(D)}
 =2^{-n}\big((1+\sqrt2)^n+(1-\sqrt2)^n+1\big).
\]
Indeed the number of 0-to-1 transitions around the cycle gives the number of components except that the all-ones word has one component and no transitions. A transition matrix \(\left(\begin{smallmatrix}1&2\\1&1\end{smallmatrix}\right)\) gives the two eigenvalue terms by its trace at power \(n\); the all-ones event adds one before normalization. A cycle of overlapping local reads therefore leaves exponentially many swaps on average, even though a single full scope on the same coordinates leaves at most two.

## 2. Add a binary linear constraint on the addresses

Let both address distributions be supported on the same binary linear code \(V\le\mathbf F_2^n\) of dimension \(k\) (an affine translate is equivalent by toggling fixed symbols). For a difference \(z=x+y\in V\), put \(D=\operatorname{supp}z\) and define
\[
 d_G(z)=\dim\{u\in V:\operatorname{supp}u\subseteq D,\
        u_i=u_j\text{ on every edge of }G[D]\}.
\]
Every alternate pair is \((x+u,y+u)\) for such a vector \(u\). The fibre has size \(2^{d_G(z)}\); in the uniform code the difference is uniform on \(V\). Code translations act transitively, preserving report equality by coordinate bit flips, so exactly the same strict convexity argument proves a sharp minimum
\[
 |V|^{-2}\mathbb E_{z\in V}2^{d_G(z)}.
\]
This is not obtained by dropping the code constraint and symmetrizing to a whole box. To implement it, use generator columns \(g_i\in\mathbf F_2^k\), writing \(z_i=w\cdot g_i\). The defining linear equations for a swap are orthogonality to \(g_i\) off \(D\) and to \(g_i+g_j\) on live edges. Hence one rank per difference gives \(d_G(z)\).

For *actual CRT addition*, assume pairwise coprime periods \(q_i>1\) with two embedded residues \(a_i,b_i\) per coordinate and \(2(a_i-b_i)\not\equiv0\bmod q_i\). This includes distinct symbols in odd periods. The three unordered symbol pairs yield distinct local sums, so modular addition is **exactly** the singleton-scope model (\(G\) edgeless), even if auxiliary overlapping chart reads are available. Write \(d(z)=\dim V_D\), the dimension of the code shortened to \(D\). The full single-copy CRT realization of the code has maximum ordered modular sum multiplicity
\[
 R_{\rm mod}=\max_{z\in V} 2^{d(z)}.
\]
Its total modular collision count is also \(|V|\) times the number of ordered disjoint-support pairs of codewords: for each \(z\), the admissible splits \(u,z+u\) are precisely those disjoint pairs summing to \(z\). The case \(R_{\rm mod}\le2\) is the established [binary intersecting-code condition](https://www.sciencedirect.com/science/article/pii/0012365X85901906) in this address realization, not a new classification of such codes.

In an arbitrary integer example \(A\subset[1,N]\) of size \(M\) whose binary CRT addresses lie in \(V\), no uniform-address assumption is needed for the collision bound. If each integer sum has at most \(R\) ordered representations and \(Q=\prod_i q_i\), then
\[
 R\ \ge\ \frac{M^2}{(1+\lfloor 2(N-1)/Q\rfloor)|V|^2}
                 \,\mathbb E_{z\in V}2^{d(z)}.
\]
The denominator counts the greatest possible number of integer-sum lifts of a modular sum; the collision probability is bounded above by the largest modular atom. The exact *uniform* peak result, unlike this energy inequality, must not be imposed on a subset omitting code addresses. Binary alphabets on many distinct coprime factors typically fall far short of critical address density; the result by itself does not force general unbounded integer multiplicity.

## 3. Sharp triangle construction for the peak, different optimizer for the average

Choose an information set of \(k\) coordinates, i.e. one on which the code projects bijectively. There is a word \(z\) equal to one on all \(k\). The projection of \(V\) on the complement of its support has rank at most \(n-\mathrm{wt}(z)\le n-k\), hence \(d(z)\ge 2k-n\). Therefore the full modular code has \(R_{\rm mod}\ge2^{2k-n}\).

This lower bound is **sharp at every integral pair \(n,k\) with \(2n/3\le k\le n\)**: take \(n-k\) disjoint triangle parity blocks \(\{000,011,101,110\}\) and \(3k-2n\) free binary coordinates. Each triangle has peak two (a nonzero difference is supported on just two coordinates), and each free coordinate has peak two. Independent direct sums multiply peak multiplicities, giving exactly \(2^{2k-n}\). This is a recursive three-coordinate building block with four allowed states.

The peak and the average are different objectives. For a single parity equation of weight \(h\), \(1\le h\le n\), the constrained block is the even code; at nonempty even \(D\) one has \(d(z)=|D|-1\) within the block, but \(d(0)=0\). Therefore
\[
 \mathbb E2^{d(z)}=(3/2)^{n-h}
                    \frac{3^h+(-1)^h+2}{2^{h+1}}.
\]
The ratio to \((3/2)^n\) is \(\tfrac12(1+(2+(-1)^h)/3^h)\), decreasing in odd weights and unchanged from each odd weight to the next even weight. When odd \(h\ge3\) the peak already equals \(2^{n-2}\), irrespective of \(h\). On five coordinates the triangle-plus-two-free block has multiplier \(63/16\); the five-coordinate parity check has the same peak but improves this to \(61/16\). Thus minimizing the peak cannot determine the optimal energy even at codimension one. For further work: optimize the average at higher codimension, and replace binary slots by larger actual residue alphabets without losing the symmetry and the precise treatment of modular aliases.

## Exact replay

Save the following as a JavaScript file and run it with Node. The replay checks all simple overlap graphs through four binary coordinates, 250 sampled binary spaces with and without overlapping reads, the cycle formula, the codimension-one energy formula and the triangle peak construction. It checks 87,932 literal pair reports and 35,500 pairs under actual CRT addition at odd moduli, as well as 2,250 box/component checks.

```js
const ck=x=>{if(!x)throw Error("bad replay");};
const cnt=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
const seq=n=>Array.from({length:n},(_,i)=>i);
const add=(m,k)=>m.set(k,(m.get(k)||0)+1);
const span=gs=>[...gs.reduce((S,g)=>new Set([...S,...[...S].map(x=>x^g)]),new Set([0]))].sort((a,b)=>a-b);
const key=(x,y,charts)=>charts.map(t=>[Math.min(x&t,y&t),Math.max(x&t,y&t)].join(",")).join("|");
let boxes=0,codePairs=0,modPairs=0,tested=0,r=97;
const rand=n=>{r=(Math.imul(r,1664525)+1013904223)>>>0;return (r>>>12)%n;};
function run(n,V,edges,arithmetic=false){
 const F=(1<<n)-1,charts=[...seq(n).map(i=>1<<i),...edges],actual=new Map(),pred=new Map;
 const f=z=>V.filter(u=>(u&z)===u&&edges.every(e=>(e&z)!==e||(u&e)===0||(u&e)===e)).length;
 for(const x of V)for(const y of V){const k=key(x,y,charts);add(actual,k);pred.set(k,f(x^y));codePairs++;}
 ck([...actual].every(([k,v])=>v===pred.get(k)));
 ck([...actual.values()].reduce((s,v)=>s+v*v,0)===V.length*V.reduce((s,z)=>s+f(z),0));
 if(V.length===1<<n)for(const z of V){
   let c=0,un=z;
   while(un){let b=un&-un;for(;;){const B=b;for(const e of edges)if((e&b)&&(e&un)===e)b|=e;if(b===B)break;}un^=b;c++;}
   ck(f(z)===2**c);boxes++;
 }
 if(arithmetic){
  const P=[3,5,7,11,13,17].slice(0,n),Q=P.reduce((s,v)=>s*v,1);
  const CRT=P.map(p=>{const q=Q/p;let i=1;while(q*i%p!==1)i++;return q*i;});
  const val=x=>CRT.reduce((s,b,i)=>s+(x>>i&1?b*(P[i]-1):b),0)%Q;
  const m=new Map;
  for(const x of V)for(const y of V){add(m,(val(x)+val(y))%Q);modPairs++;}
  ck(m.size===actual.size);
  ck([...m.values()].reduce((s,v)=>s+v*v,0)===V.length*V.reduce((s,z)=>s+f(z),0));
  ck(Math.max(...m.values())===Math.max(...V.map(f)));
 }
 tested++;
}
for(let n=1;n<=4;n++){
 const E=seq(n).flatMap(i=>seq(i).map(j=>(1<<i)|(1<<j)));
 const V=seq(1<<n);
 for(const g of seq(1<<E.length))run(n,V,E.filter((_,i)=>g>>i&1));
}
for(let n=2;n<=6;n++){
 const E=seq(n).flatMap(i=>seq(i).map(j=>(1<<i)|(1<<j)));
 for(let k=0;k<50;k++){
  const V=span(seq(1+rand(n)).map(()=>1+rand((1<<n)-1)));
  run(n,V,E.filter(()=>rand(3)===0));run(n,V,[],true);
 }
 for(let h=1;h<=n;h++){
   const V=seq(1<<n).filter(x=>cnt(x&((1<<h)-1))%2===0);
   const force=V.reduce((s,z)=>s+V.filter(u=>(u&z)===u).length,0);
   ck(force*4===(3**h+(-1)**h+2)*3**(n-h));
 }
}
for(let s=0;s<=2;s++) for(let t=0;t<=5-2*s;t++){
 const gs=[];for(let i=0;i<s;i++)gs.push(3<<(3*i),5<<(3*i));
 for(let i=0;i<t;i++)gs.push(1<<(3*s+i));
 const V=span(gs);
 ck(Math.max(...V.map(z=>V.filter(u=>(u&z)===u).length))===2**(s+t));
}
for(let n=3;n<=10;n++){
 const E=seq(n).map(i=>(1<<i)|(1<<((i+1)%n)));
 let sum=0;
 for(const z of seq(1<<n)){let c=0;for(let i=0;i<n;i++)if((z>>i&1)&&!(z>>((i+n-1)%n)&1))c++;sum+=2**(z===((1<<n)-1)?1:c);}
 let i0=2,i1=2;for(let i=2;i<=n;i++)[i0,i1]=[i1,2*i1+i0];
 ck(sum===i1+1);
}
console.log({tested,boxes,codePairs,modPairs});
```
