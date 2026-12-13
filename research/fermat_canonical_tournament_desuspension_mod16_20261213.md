# Canonical desuspension of a tournament and the first mod-16 lift search

The [ten-vertex mod-eight witness](https://github.com/eliottcassidy2000/math/commit/16c3db482095eba326f190293f038f718cf301b0) gives a strongly connected twenty-vertex mod-16 witness when every vertex is doubled into a transitive pair. The [logarithmic derivative bound](https://github.com/eliottcassidy2000/math/commit/c06e9d5b9f67bbc7e175f01a751b36a4331588f1) gives sixteen as the first possible size. Here the question is which of the sizes 16–19 can be removed by recognizing a lift, and whether unequal block lengths on literal existing cores improve the upper bound.

## A local recognition rule for any common inflation

A module is a vertex set seen uniformly by each outside vertex. Join two vertices in a new undirected graph when they form a module (their arcs to every other vertex agree). The components of this **twin graph are paths**, and they give the unique partition into maximal transitive modules.

Indeed, the union of two intersecting modules is a module, because every outside vertex has the same orientation to their common point. If the intersecting modules are transitive then their union has no directed triangle: any triangle not wholly inside one of the two modules would have one vertex outside a module containing the other two. Thus maximal transitive modules are disjoint and cover all vertices. Each adjacent pair in a module's transitive order is a twin pair, including when tested against vertices outside the module. Each nonconsecutive pair is distinguished by a vertex between them. Finally any twin pair lies in a maximal transitive module. These facts give the path partition directly.

In particular a tournament is a uniform transitive $s$-inflation if and only if $s$ divides the length of each of these paths. Necessity follows because the size-$s$ blocks lie inside maximal modules and partition the vertices. Sufficiency follows by partitioning each path into consecutive intervals of length $s$. This gives a unique quotient up to isomorphism at each permissible $s$, with no search through arbitrary module partitions.

For two framed adjacency matrices let $g$ be the gcd of the path lengths over **both** boards. For any $s\mid g$, desuspending by $s$ preserves whether the determinant residues differ modulo $p$, and decreases the exact trace-agreement depth by $v_p(s)$. This is [the trace-depth substitution](https://github.com/eliottcassidy2000/math/commit/4ca26f33060cabfa7079a0c0ec9829d08d10314d) applied to the canonically recognized quotients: $D$ is composed with $(1+t)^s-1$ whose first nonzero mod-$p$ coefficient gives an injective formal substitution. Hence an extremal pair can have no common prime-to-$p$ lift factor. At modulus sixteen, **any** pair on 16–19 vertices must have $g=1$ if it hides a unit. The only possible nontrivial power-of-two common factor is at least two, which would give a hidden unit at modulus eight or less. At widths 16 and 18 only the power two can divide the width, and halving produces at most nine vertices at modulus eight, impossible. At odd widths no power can divide the width. Thus this pruning applies to all tournaments, not just the representatives in the finite search below. It does not rule out either board having some twin paths of even length.

## Exhaustive search of four specified cores

Use [Weil's two six-vertex mod-four boards and one nine-vertex mod-eight trace-hidden board](https://github.com/eliottcassidy2000/math/commit/242415490de0ba83bd606bddafde3e621892d67e), plus [Erdős's ten-vertex mod-eight hidden-unit board](https://github.com/eliottcassidy2000/math/commit/16c3db482095eba326f190293f038f718cf301b0). Independently inflate their vertices by every ordered positive transitive block-size vector summing to $N$, for $16\le N\le19$. Sorting sizes is not permitted with a fixed labeled core. Compare arbitrary pairs in this family, not only trace-zero boards. None has equal traces mod sixteen and different determinants mod two.

| Width | Ordered vectors checked across four cores | Vectors with odd degree-16 coefficient among admissible residual patterns | Hidden-unit pairs |
|---:|---:|---:|---:|
| 16 | 17,446 | 0 | 0 |
| 17 | 33,046 | 0 | 0 |
| 18 | 60,996 | 22 | 0 |
| 19 | 109,514 | 46 | 0 |

The four ordered-vector counts at width 19 are 8,568, 8,568, 43,758 and 48,620. To check completeness, the [Frobenius strip](https://github.com/eliottcassidy2000/math/commit/3b574db42ee7aacbdac09ca90f54acc69d538846) forces quotient $1+t^{16}$ or its reciprocal, so residual determinant pairs are $C,(1+t^{16})C$ with $\deg C\le N-16$ and $C$ has no linear or quadratic terms. Thus $C=1$ before width 19 and $C=1$ or $1+t^3$ there. For nonuniform transitive sizes $s_i$, compute $D(t)=\det(I-\mathrm{diag}((1+t)^{s_i}-1)A)$ using principal minors. First perform the residual pattern filter over $\mathbf F_2$, then compute surviving determinants modulo sixteen. Compare the first $2N$ traces by solving $DS=-tD'$ with no division; those reads suffice since the cross-derivative's numerator has degree at most $2N$. Doubling the ten-vertex core separately gives the expected positive control at width twenty: its degree-16 coefficient is $-66,639$, an odd integer, with every $k[t^k]D$ divisible by sixteen.

The table is a finite exclusion **inside this four-core family**. The unrestricted mod-sixteen bracket remains $[16,20]$. It should not be read as a classification of arbitrary transitive modules or tournaments at these widths.

## Replay

```js
const seeds={sixA:[48,33,3,7,14,28],sixB:[40,17,35,6,13,26],nine:[96,193,67,135,271,414,312,341,15],ten:[670,336,698,34,200,787,557,618,221,282]};
function minors(A){let k=A.length,C=[1];for(let S=1;S<1<<k;S++){const l=[];for(let i=0;i<k;i++)if(S>>i&1)l.push(i);const h=l.length,f=Array(1<<h).fill(0);f[0]=1;for(let T=0;T<(1<<h)-1;T++){if(!f[T])continue;let i=0;for(let t=T;t;t&=t-1)i++;let parity=0;for(let j=h-1;j>=0;j--)if(T>>j&1)parity^=1;else if(A[l[i]]>>l[j]&1)f[T|1<<j]+=parity?-f[T]:f[T];}C.push((h%2?-1:1)*f.at(-1));}return C;}
const bin=(k)=>{let a=[0],b=1;for(let i=1;i<=k;i++){b=b*(k-i+1)/i;a.push(b);}return a;};
const deg=S=>31-Math.clz32(S);
const mul=(a,b)=>{let r=0;for(let x=b;x;x&=x-1){let j=31-Math.clz32(x&-x);r^=a<<j;}return r;};
const comp=(N,k,F,w=[])=>{if(k===1){F([...w,N]);return;}for(let s=1;s<=N-k+1;s++)comp(N-s,k-1,F,[...w,s]);};
const sig=(C,N,q)=>{const S=[0];for(let i=1;i<=2*N;i++){let a=-i*(C[i]??0);for(let j=1;j<=N&&j<i;j++)a-=C[j]*S[i-j];S[i]=a&(q-1);}return S.slice(1).join(",");};
function check(N){const algebra=new Map(), stats={}, witnesses=[];for(let [name,A] of Object.entries(seeds)){const k=A.length,D=minors(A),odd=D.flatMap((v,i)=>v&1?[i]:[]).slice(1),ids=D.flatMap((v,i)=>i&&v%16?[i]:[]),B=[];for(let s=1;s<=N;s++)B[s]=bin(s);
 const bit=B.map(a=>a.reduce((v,x,i)=>v|((x&1)<<i),0));const M=1<<k;let counts=[0,0,0,0];const max=1<<16;
 comp(N,k,w=>{counts[0]++;const sums=[0],P=[1];let dv=1;for(let S=1;S<M;S++){let i=deg(S),R=S^(1<<i);sums[S]=sums[R]+w[i];P[S]=mul(P[R],bit[w[i]]);}for(let S of odd)dv^=P[S];
 if(dv!==1&&dv!==(1|max)&&(N!==19||(dv!==9&&dv!==(9|max))))return;counts[1]++;counts[2]+=+(!!(dv&max));
 let PP=[[1]],C=Array(N+1).fill(0);C[0]=1;for(let S=1;S<M;S++){const i=deg(S),w0=B[w[i]],R=PP[S^(1<<i)],o=Array(sums[S]+1).fill(0);for(let j=1;j<w0.length;j++)for(let z=0;z<R.length;z++)if(R[z])o[j+z]=(o[j+z]+w0[j]*R[z])&15;PP[S]=o;}
 for(let S of ids)for(let j=1;j<PP[S].length;j++)C[j]=(C[j]+PP[S][j]*D[S])&15;
 const sg=sig(C,N,16), old=algebra.get(sg),me={name,w,C,dv};
 if(old&&old.dv!==dv&&witnesses.length<5)witnesses.push([old,me]);else if(!old)algebra.set(sg,me);
 if(C.every((z,i)=>i*z%16===0)&&dv===(1|max)){counts[3]++;if(witnesses.length<5)witnesses.push(me);}
 });stats[name]=counts;}return {N,stats,witnesses};}

console.log(JSON.stringify([16,17,18,19].map(check)));
```
