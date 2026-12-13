# Shared Catalan fibre budgets: an exact residue obstruction and a bisection objective

The [Catalan central period lattice](https://github.com/eliottcassidy2000/math/commit/60e90267072410b1916258a46d1659991e5975db) is local to one old triangle. Combine it with [unique-page chart factorization](https://github.com/eliottcassidy2000/math/commit/7ac3115b6c85b0f09737ebe43566a362321d5c81) to see exactly how the lattice can obstruct *simultaneous* tightness, even well inside every local chamber. This does not force gains for unrestricted [Erdős #600](https://www.erdosproblems.com/600).

Work with a one-page host whose old vertices are designated centers and shores, with exactly one designated center in each old triangle. Each center vertex is given fibre size 2k, k≥2. For each old triangle the two shore sizes are b,c, assumed deep in the central chamber. Let H be the graph of old shore—shore edges. Each is the base edge of one chart, so chart scores add even if many charts share a shore vertex or a center vertex. Let C=Catalan(k), p=2k+1 (not necessarily prime), and let γ be the [per-large-shore-vertex central slope](https://github.com/eliottcassidy2000/math/commit/12f5eabf5a59ff111c78f79d17d5e79169c74004).

## Tightness around cycles

The local width pair is tight exactly when both are multiples of C and

    (b/C)+(c/C) = 0 mod p.

Indeed, for b=C u and c=C v the adjugate lattice conditions are (k+1)u−kv and (k+1)v−ku divisible by p. Both reduce to −k(u+v)=0 mod p, and k is coprime to p. Thus simultaneous tightness is exactly the signed constraint r_v=−r_u along every edge of H, with r_v=w_v/C mod p. In a bipartite component the two shores can take opposite residues. In a component with an odd cycle every residue must be zero, since p is odd. This is an arithmetic loss of a degree of freedom in the shared allocation, not a new local inequality.

If widths may range over given integer intervals wholly inside the deep chamber (all endpoint combinations satisfy the depth and aspect-ratio promise), the *existence* of a tight allocation of prescribed total mass now has a basic finite test. For each component try a residue r and its compelled signs, or only zero in a nonbipartite component. At a vertex the allowed widths for a fixed residue form an arithmetic progression of step Cp; so the possible component sums form a progression of the same step, from the sum of minima to the sum of maxima. Combining the at-most-p progressions per component gives the exact mass test. Isolated vertices with no charts can be carried as independent free intervals. The test says nothing about the best loss when no tight allocation exists.

## At two prescribed widths, minimizing loss is maximum bisection

Fix any nonzero residue r mod p. Choose two allowed widths w_+=C(pt+r) and w_−=C(pt−r), using a representative 0<r<p and sufficiently large t. Prescribe total shore mass so exactly half the shore vertices take w_+ and half take w_−. Take H to be any even-order regular triangle-free graph. It is realized by a one-page host: for every edge uv add a private center vertex adjacent to u,v and keep the edge uv. Triangle-freeness of H ensures there are no accidental old triangles. Fibres now have one fixed center width and these two shore options.

A crossing pair (+,−) attains its central LP bound exactly. The two same-sign pairs have strictly positive losses d_+ and d_−, fixed for all sufficiently large t by local periodicity. The sum of the relaxed chart values equals γ deg(H) times the prescribed shore mass, a constant. In a balanced bisection of a regular graph the numbers of edges within the two parts are equal, by subtracting their incident degree sums. Therefore, if b(H) is the maximum number of crossing edges in a bisection, the **exact optimum projected loss** is

    (d_+ + d_−) · (|E(H)| − b(H)) / 2.

This is an equivalence of exact objectives for the stated two-width model, not a complexity claim about unrestricted #600. One can optimize every chart in isolation and still incur unavoidable global loss. For example take disjoint pairs of 5-cycles: a balanced choice loses at least one chart per cycle, and alternating the 2/3 imbalances attains this lower bound. Thus the loss grows linearly with the number of components even though each chart individually admits a zero-loss width pair. Unlike the [0/2 clone bisection](https://github.com/eliottcassidy2000/math/commit/f8b9359abd21bc85ad5bd1645a80d516af01da5d), this loss is caused by gluing actual tight thick charts, not by the triangle parity term.

## Replay

The modular reduction and the smallest even balanced odd-cycle example can be checked without reproducing the local chart LP.

```js
const ck=(x,m)=>{if(!x)throw Error(m)};
const C=(n,k)=>{let r=1n;for(let i=1n;i<=k;i++)r=r*(n-i+1n)/i;return r;};
for(let k=2n;k<=5n;k++){
 const c=C(2n*k,k)/(k+1n),p=2n*k+1n;
 for(let u=-20n;u<=20n;u++)for(let v=-20n;v<=20n;v++){
  const a=((k+1n)*u-k*v)%p===0n&&((k+1n)*v-k*u)%p===0n;
  ck(a===((u+v)%p===0n),"sum residue");
 }
 const T=100n,r=1n,W=[c*(p*T-r),c*(p*T+r)];
 const d=(b,c0)=>((k+1n)*b-k*c0)%(p*c)===0n&&((k+1n)*c0-k*b)%(p*c)===0n;
 ck(d(W[0],W[1])&&!d(W[0],W[0])&&!d(W[1],W[1]),"two widths");
}
const E=Array.from({length:10},(_,i)=>[i,5*Math.floor(i/5)+(i%5+1)%5]);
let best=0;
for(let m=0;m<(1<<10);m++)if(m.toString(2).replaceAll("0","").length===5){
 let cut=0,p=0,q=0;
 for(const [i,j]of E){const a=m>>i&1,b=m>>j&1;if(a!==b)cut++;else if(a)p++;else q++}
 ck(p===q,"balanced same-sign counts");best=Math.max(best,cut);
}
ck(best===8,"two odd cycles");

```
