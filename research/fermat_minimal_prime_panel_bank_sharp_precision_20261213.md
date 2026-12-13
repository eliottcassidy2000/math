# Sharp multiway precision at the smallest odd-prime panel bank

This closes the smallest-rank case left open by [Littlewood's signed-box precision result](https://github.com/eliottcassidy2000/math/commit/eec26bf750fb34aebce1fded0e61757e6a811ca8). [Hadamard's threshold](https://github.com/eliottcassidy2000/math/commit/6c6041e8a3740f3bffb13c15ff650645d74fd110) gives the first unsafe bank size but not the sharp loss there. The construction below uses two *Latin hypercubes*, not an additive perturbation of a positive uniform table, which is unavailable at this bank size. A Latin hypercube is the value table of a quasigroup, meaning the output is permutation-valued along every coordinate line; see [Krotov–Potapov's discussion](https://arxiv.org/abs/0912.5453).

**Theorem.** Let $p\ge5$ be prime and $r\ge2$. At the smallest bank of $N=p^{r-1}$ addresses, the largest possible loss in normalized contraction of $r$ scalar panels, subject to safety of every proper subpanel, is exactly
$$
(r-1)(p-1)-r
$$
digits of $\pi=\zeta_p-1$. One bank attains this simultaneously at **every** frequency having all $r$ coordinates nonzero. In particular three panels on 25 addresses can lose five ramified digits although every pair is independent uniform.

## Upper bound and exact extremizer test

A safe law is uniform on an affine coset. Indeed, an integral normalized character coefficient has conjugates of absolute value at most one; if nonzero its nonzero integral norm forces absolute value one, so the character is constant on the support. Fourier inversion gives the affine-coset criterion. If some proper safe marginal has a deterministic nonzero character, solve for one scalar read as an affine function of the others: the full law is then the affine graph of a safe marginal and is safe. Thus any counterexample here has every proper marginal independent uniform. At $N=p^{r-1}$, every line of the incidence table sums to one, so the table is literally a quasigroup graph.

Let $x$ run over its output rows with multiplicity, and fix a full-support frequency $u$. Write $U=\sum_x\zeta_p^{u\cdot x}$. Every nontrivial proper character sums to zero, so
$$
\sum_x\prod_{j=1}^r(\zeta_p^{u_j x_j}-1)=U+(-1)^rN.
$$
The product on each row is divisible by $\pi^r$. The term $N$ has valuation $(r-1)(p-1)>r$; reduction after division by $\pi^r$ gives the finer test
$$
\pi^{-r}U\bmod\pi=\left(\prod_{j=1}^r u_j\right)\sum_x\prod_{j=1}^r x_j\quad\text{in }\mathbf F_p.
$$
Thus the scalar top moment $M=\sum_x\prod_jx_j$ determines whether every full coefficient has extremal valuation simultaneously. The normalized upper bound follows by dividing by $N$.

## A two-symbol switch inside a Latin hypercube

Start a $p$-symbol Latin square with the identity first row and with a fixed-point-free permutation second row that swaps 0 and 1 and cycles the remaining $p-2$ symbols. This is a valid two-row Latin rectangle. With $h<p$ rows filled, the bipartite graph of columns and still-available symbols is $(p-h)$-regular, so Hall's condition follows by counting edges from a set of columns. Add its matching as the next row and repeat. The resulting operation $*$ contains binary XOR on the subalphabet $\{0,1\}$.

Define $Q$ by left-associated iteration of $*$ on the first $r-1$ coordinates (for one coordinate use the identity). Each slice in one input is a permutation; the restriction to the binary cube is parity. Define $Q'$ by flipping the output 0↔1 on this cube and leaving all other values unchanged. On any coordinate line either nothing changes or the two outputs 0,1 are exchanged, so $Q'$ is still a quasigroup. The graph histograms differ by a signed unit checkerboard on $\{0,1\}^r$, with no other changes.

The top moments of the two graphs differ by $(\pm1)$ modulo $p$, because only the all-ones output word in the changed cube has a nonzero product of coordinates. At least one graph therefore has nonzero top moment. The same graph attains the extremal loss for every full-support coefficient by the test above. No assumption about the rest of the completed Latin square is needed.

For example at $p=5,r=3$ a Hall completion in increasing column/symbol order gives top moments 3 and 4, so both graphs attain the five-digit loss. The switch alters just four graph rows (eight output cells), and each of the three two-panel tests remains exactly uniform. This illustrates a true higher-arity denominator, not an error bound from repeated pair contractions. It says nothing about unnormalized multiplication, complex norm certificates, or constructing an analytic absolute shtuka.

## Combined rank law for the scalar panel model

Proper independent marginals require address exponent $d\ge r-1$. At $d=r-1$ binary and ternary quasigroup graphs are affine and safe, while for $p\ge5$ this note gives the optimal positive loss. At $d\ge r$, [the uniform-table trade theorem](https://github.com/eliottcassidy2000/math/commit/eec26bf750fb34aebce1fded0e61757e6a811ca8) gives exact worst loss $d(p-1)-r$ (including zero for $p=2,d=r$). Thus the pure scalar shared-address model is completely sharp across prime powers. It remains a model of marked projection and contraction, not a result that actual marked tournament tensor traces satisfy these hypotheses.

## Exact finite replay

This JavaScript checks the matching construction, every proper maximal projection, and the top moment switch for p=5, 7, 11 and r=2, 3, 4.

```js
console.log((()=>{function latin(p){let L=[Array.from({length:p},(_,j)=>j),[1,0,...Array.from({length:p-2},(_,j)=>j===p-3?2:j+3)]];while(L.length<p){let owner=Array(p).fill(-1);function aug(i,seen){for(let j=0;j<p;j++)if(!seen[j]&&!L.some(row=>row[i]===j)){seen[j]=1;if(owner[j]<0||aug(owner[j],seen)){owner[j]=i;return true;}}return false;}for(let i=0;i<p;i++)if(!aug(i,[]))throw Error("matching");let row=[];owner.forEach((c,j)=>row[c]=j);L.push(row);}return L;}let out=[];for(let p of [5,7,11]){const L=latin(p);for(let r=2;r<=4;r++){const mod=(x)=>(x%p+p)%p;let ms=[0,0], seen=Array.from({length:2},()=>Array.from({length:r},()=>new Set()));for(let enc=0;enc<p**(r-1);enc++){let ar=[],n=enc;for(let i=1;i<r;i++){ar.push(n%p);n=Math.floor(n/p);}const y=ar.reduce((s,x)=>L[s][x],0);const z=ar.every(x=>x<2)?1-y:y;for(let [j,v] of [y,z].entries()){const w=[...ar,v];ms[j]=mod(ms[j]+w.reduce((a,b)=>a*b,1));for(let k=0;k<r;k++)seen[j][k].add(w.filter((_,f)=>f!==k).join());}}if(!seen.flat().every(s=>s.size===p**(r-1))||!ms.some(Boolean)||mod(ms[1]-ms[0])!==mod((-1)**(r-1)))throw Error("failed "+JSON.stringify([p,r,ms]));out.push([p,r,ms]);}}return out;})());
```
