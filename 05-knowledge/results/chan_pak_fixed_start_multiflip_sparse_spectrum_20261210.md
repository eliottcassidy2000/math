# Fixed-start tournament gains under several flips: an exact strip formula

Fix a positive Hamilton path count $H$ and reverse at most $k\ge1$ arcs of a tournament having exactly that count. The number of distinct positive gains at most $X$ is
$$
 O_{H,k}\!\big((1+\log(2+X))^{2k-1}\big).
$$
The exponent is **sharp for two flips**, even from a transitive start: $\Theta((\log X)^3)$, as opposed to the one-flip doubling rays. For general fixed $k$ the lower bound is $\Omega_k((\log X)^{\lfloor3k/2\rfloor})$ from ordered groups of crossings, and the two-flip example below shows why treating all flips independently can lose a factor of $\log X$. Here the order of the tournament is unrestricted; neither this theorem nor its restrictions applies to the full Chan–Pak count spectrum. For the original count problem see [Chan–Pak, §1.7](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf).

This extends the seminar's [fixed-gain finite-core census](https://github.com/eliottcassidy2000/math/tree/50cdb8dd65116ca4695d0395cb65a0f2f71099e8/05-knowledge/results/chan_pak_fixed_gain_finite_core_20261210) and [Parmenides's fixed-start single-flip rays](https://app.slack.com/archives/C0CR5PHT4LR/p1796937803912239). [Euler's two-apex probes](https://app.slack.com/archives/C0CR5PHT4LR/p1796937828375329) suggest keeping the ordered core until the last step: a path can have multiple passages through the same cut, and a forced nonempty passage must not be mistaken for a legal direct edge.

## 1. The retained core and exact counts

Factor the original tournament into its chain of strong components. A nonsingleton component of order $n_i$ has $h_i\ge n_i\ge3$ Hamilton paths, by the directed Hamilton cycle theorem for strong tournaments and rotation. The component counts multiply to $H$; hence the sum of nonsingleton orders is at most $H$ (for two factors at least two, their product is at least their sum). Retain all nonsingleton vertices and all endpoints of flipped arcs. The resulting core has at most $H+2k$ vertices. Keeping its original component partition and order as part of the data, it comes from a finite list. An unretained vertex is an untouched singleton in that order. The components that contain flip endpoints are called marked. Between consecutive marked components is an interior strip; there are at most $2k-1$. A strip may contain any of the finite core's unmarked nonsingleton components as well as singleton vertices.

For each permutation of the core vertices, add two virtual boundaries, before everything and after everything. Call a slot the space between adjacent entries in the resulting path order. Each singleton can be inserted in a slot if its component lies strictly between the components of the slot's endpoints, in forward order. A virtual boundary has its indicated extreme component. Within a slot the inserted vertices appear in their unique ordinal order. If two adjacent actual endpoints do not have the required arc after the flips, the slot must be nonempty. Call it forced. If such a slot is nonforward in component order, discard the permutation: it cannot contain any singleton. Every remaining forced slot is a forward crossing of a flipped arc and has both endpoints marked. Their number is at most $k$.

For each surviving core permutation, use inclusion–exclusion on forced slots to count all valid placements. For a subset $J$ of the forced slots, prohibit using those slots. At any singleton location $v$, the number of available slots before prohibitions is
$$
 1+\#\{\text{backward steps of the core permutation across the cut at }v\}.
$$
Indeed the signed count of crossings telescopes to one between the two virtual boundaries. All backward steps between components must be original flipped arcs used in reverse. With $J$ prohibited, subtract the number of intervals of those forward slots containing the cut. Both contributions are constant within each strip, since every interval endpoint lies in a marked component. Thus even if some unmarked strong components are inside a strip, the singleton placement count depends **only** on the total number $g_i$ of untouched singletons there. Writing $r_i(J)$ for this integer number of available slots gives the exact answer for a core permutation:
$$
 \sum_{J\subseteq{\rm forced}}(-1)^{|J|}\prod_i r_i(J)^{g_i},
 \qquad 0^0=1.
$$
The exterior strips have $r=1$ even after prohibitions, so disappear. The bases are integers from 0 to $k+1$. Summing over permutations and subtracting $H$ enumerates exactly the gains, including those from flips that lose original paths. An unmarked singleton in each slot has no other effect. In particular one can relocate all singleton vertices of a strip to just one gap between marked components, without changing either count. This provides an exact finite-core answer in a bounded number of integer parameters.

## 2. Why the exact formula counts only polylogarithmically many gains

In each template stratify the strip lengths by their values clipped at $k+1$. In such a stratum, whether a given core permutation is feasible is fixed: use the representative with each strip's vertices at one position, and retain one assigned vertex witnessing each forced slot in any admissible placement. There are at most $k$ witnesses in total. Decreasing a long strip to $k+1$ preserves all required witnesses (relabel within that strip arbitrarily), and padding a feasible long strip preserves feasibility by using any available slot. The empty and short strips have fixed lengths.

Fix a stratum and consider one of its long strips. If no feasible permutation has at least two slots available there before prohibitions, changing its length has no effect on the final count: for each feasible permutation all additional vertices have one mandatory location in slot order, and feasibility stays fixed. If some feasible permutation has two or more available slots, keep a witness for each forced slot and assign all remaining vertices in that strip to either of two slots independently, keeping other strips fixed. This gives at least $2^{g_i-k}$ paths. Therefore every potentially relevant long length, for a gain at most $X$, satisfies $g_i\le k+\log_2(H+X)$. At most $2k-1$ interior lengths are relevant. The other lengths can be replaced by capped representatives, or ignored. There are finitely many templates and clipped strata depending only on $H,k$. This proves the upper bound without estimating a signed exponential sum from below.

## 3. Two crossing flips read three independent scales

Start with a transitive tournament and ordered marked vertices $a<b<c<d$. Reverse $a\to c$ and $b\to d$. Let $m,n,\ell$ be the numbers of intervening singletons in the three gaps, and take all three positive. The exact gain is
$$
 G(m,n,\ell)=2^{n+1}(2^m+2^\ell)+2^{m+\ell+1}3^n.
$$
For a direct finite check, the core order $abcd$ contributes one original path. The orders $acdb,adbc$ contribute $2^{n+\ell}$ each, $bcad,cabd$ contribute $2^{m+n}$ each, and $cadb,dbca$ contribute $2^{m+\ell}3^n$ each. These are exactly the nonzero monomials after the preceding inclusion–exclusion; all other permutations have no valid contribution for positive gaps. This also shows the original path is retained. The $3^n$ term comes from actual three-way assignments in the overlap, not multiplying two independent doubling gains.

On $1\le n<m<\ell$ the gain determines all three lengths. First write $G=2^vU$ with $U$ odd. Then $v=n+m+1$ and
$$
 U=1+2^{\ell-m}+2^{\ell-n}3^n.
$$
Read $d=v_2(U-1)=\ell-m$; then $n=v_3(U-1-2^d)$, and finally $m=v-1-n,\ \ell=m+d$. Three disjoint intervals of lengths proportional to $\log X$, lying in increasing order within a sufficiently small multiple of $\log X$, give $\Omega((\log X)^3)$ distinct gains at most $X$. For any attainable fixed $H$, append an unchanged ordinal component or tournament of count $H$, multiplying every gain by $H$ and proving sharpness there too.

For arbitrary fixed $k$ a simpler lower bound uses $k$ disjoint transitive intervals, each with one reversed extreme arc enclosing $m_i\ge1$ singletons. Its Hamilton path count becomes $1+2^{m_i}$. The joint gain is $\prod_i(1+2^{m_i})-1$. Choose the $m_i$ distinct in $[M,\lfloor3M/2\rfloor]$. Reduction of this gain modulo $2^{2M}$ leaves $\sum_i2^{m_i}$, identifying the unordered set exactly. Taking $M$ a sufficiently small multiple of $\log X$ proves the $\Omega_k((\log X)^k)$ bound. One can strengthen this to $\Omega_k((\log X)^{\lfloor3k/2\rfloor})$ by using $\lfloor k/2\rfloor$ ordinal blocks of the preceding crossing construction, with one single-flip block if $k$ is odd. To decode a product of their counts, choose scales $T_j=8^j M$ in ordinal order. In crossing block $j$ take $n\in[T_j,2T_j)$, $m\in[2T_j,3T_j)$, $\ell\in[3T_j,4T_j)$; in a single-flip block take $m\in[3T_j,4T_j)$. Each count is $1\bmod 2^{3T_j}$ and is strictly smaller than $2^{12T_j+4}$. For large $M$ this upper bound is below $2^{3T_{j+1}}$. Reduce the product modulo $2^{3T_2}$ to read its first block count exactly, divide it out, and repeat. The remaining block is read directly, and the valuations above then recover each block's own input lengths. The logarithm of the product is $O_k(M)$, whereas the number of independent choices is $M^{3\lfloor k/2\rfloor+(k\bmod2)}$. This proves the stronger lower bound. Again it extends to any attainable fixed $H$ by ordinal product. The optimal exponent for $k\ge3$ is not decided here.

## Replay

This compares the signed core formula against independent Hamilton subset DP on 220 small ordinal starts (including one three-cycle in half the tests, and one to three flips) and checks all 27 crossing-flip triples with gaps 1 to 3. It returns 247.

```js
let st=1007989;function rand(n){st=(1664525*st+1013904223)>>>0;return st%n}
function dp(A){const n=A.length,q=1<<n, d=Array.from({length:q},()=>new Float64Array(n));for(let i=0;i<n;i++)d[1<<i][i]=1;for(let s=1;s<q;s++)for(let i=0;i<n;i++)if(d[s][i])for(let j=0;j<n;j++)if(!(s>>j&1)&&A[i][j])d[s|1<<j][j]+=d[s][i];return d[q-1].reduce((a,b)=>a+b)}
function core(A,B,flips,nontriv){const n=A.length,C=B.map((_,i)=>i).filter(i=>nontriv.has(B[i])||flips.some(f=>f.includes(i)));const marks=[...new Set(flips.flat().map(x=>B[x]))].sort((a,b)=>a-b);const free=B.map((_,i)=>i).filter(i=>!C.includes(i));const m=marks.length+1, gs=Array(m).fill(0), rep=Array(m).fill(-1);for(const i of free){const x=marks.filter(u=>u<B[i]).length;gs[x]++;rep[x]=B[i]}
let h=0;
function rec(p,left){if(left.length){for(const j of left)rec([...p,j],left.filter(x=>x!==j));return}
const s=[-1,...p,n], opt=[];let must=0;
for(let j=0;j<s.length-1;j++){const a=s[j],b=s[j+1],xmin=a<0?-1:B[a],xmax=b===n?Infinity:B[b],allow=rep.map(x=>x>=0&&xmin<x&&x<xmax);if(a>=0&&b<n&&!A[a][b]){if(!allow.some(Boolean))return;opt.push([allow,true]);must++}else opt.push([allow,false]);}
for(let mask=0;mask<(1<<must);mask++){let sign=1,j=0,r=Array(m).fill(0);for(const [al,f] of opt){if(f&&(mask>>j++&1)){sign*=-1;continue}for(let i=0;i<m;i++)r[i]+=al[i]}h+=sign*r.reduce((z,x,i)=>z*x**gs[i],1)}
}rec([],C);return h}
function make(sizes,flips){const B=sizes.flatMap((s,i)=>Array(s).fill(i)),n=B.length, A=Array.from({length:n},()=>Array(n).fill(false)), non=new Set(sizes.map((s,i)=>s>1?i:-1));for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){A[a][b]=B[a]!==B[b]||b-a===1;A[b][a]=!A[a][b];}for(const [a,b] of flips)[A[a][b],A[b][a]]=[A[b][a],A[a][b]];return [A,B,non]}
let tested=0;
for(let t=0;t<220;t++){const sizes=Array(5+rand(4)).fill(1);if(t%2===0)sizes[rand(sizes.length)]=3;const n=sizes.reduce((a,b)=>a+b),f=[];const k=1+t%3;while(f.length<k){const i=rand(n),j=rand(n);if(i!==j&&!f.some(z=>z.includes(i)&&z.includes(j)))f.push([i,j])} const [A,B,N]=make(sizes,f);const x=dp(A),y=core(A,B,f,N);if(x!==y)throw Error(JSON.stringify([sizes,f,x,y]));tested++}
for(let m=1;m<=3;m++)for(let n=1;n<=3;n++)for(let l=1;l<=3;l++){const f=[[0,m+n+2],[m+1,m+n+l+3]], [A]=make(Array(m+n+l+4).fill(1),f);const x=dp(A),y=1+2**(n+1)*(2**m+2**l)+2**(m+l+1)*3**n;if(x!==y)throw Error([m,n,l,x,y]);tested++}
console.log(tested);
```
