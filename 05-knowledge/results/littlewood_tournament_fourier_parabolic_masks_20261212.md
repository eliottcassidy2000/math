# The nine-vertex Fourier register: exact subset restrictions and a three-vertex recentered product

Start from the [nine-vertex matrix carrier](https://github.com/eliottcassidy2000/math/commit/313f190b3d17f60e3245921a39d1e4cb3fde3ac6). Its outgoing sign blocks $C_0,C_1$ are positive at differences $\{0,1,2\}$ and $\{0,3,6\}$ in $\mathbb Z/9$, respectively. On the full fibers both blocks have constant row and column sums $-3$, and the marked cube-root wave reads $0$ versus $6$.

**Result.** Require the source and target masks to retain all three phases, and require the restricted two sign blocks to preserve fiber constants in both directions with identical coefficients independently of the bit. Among all masks there are just ten ordered pairs: the full pair and nine rotated copies of
\[
 S=\{0,2,4\},\quad T=\{1,3,5\}.
\]
Thus no proper *common* mask works. However, staggered masks $S,S+1,S+2$ on three banks still compute arbitrary binary matrix products after subtracting the **full known all-zero baseline**. They use three retained vertices per fiber. This is not descent of the original scalar-shift operator.

## Classification

Because $C_1$ has a positive sign exactly when the two phases agree, its row sums are $2|T\cap (x+3\mathbb Z)|-|T|$. Constant row sums, with every phase present in $S$, force the three target phase multiplicities equal. Column sums force the corresponding source equality. Write these two multiplicities as $a$ and $b$. For $C_0$ to have the same sums, every window $\{x,x+1,x+2\}$ based at $x\in S$ must contain $b$ target vertices, and every backwards window $\{y-2,y-1,y\}$ at $y\in T$ must contain $a$ source vertices. This criterion is necessary and sufficient, including the reverse block $-C_i^\mathsf T$.

The following exhaustive integer certificate checks the remaining $55^2=3025$ pairs, with 27 size-three, 27 size-six, and one size-nine mask. It asserts both directions, not just the displayed examples.

~~~js
const range=Array.from({length:9},(_,i)=>i), masks=[];
const mod=(x,n)=>(x%n+n)%n;
const rotate=(S,h)=>S.map(x=>mod(x+h,9));
const code=S=>S.reduce((m,x)=>m+(1<<x),0);
for(let m=1;m<512;m++){
 const S=range.filter(x=>(m>>x)&1);
 const n=[0,1,2].map(j=>S.filter(x=>x%3===j).length);
 if(n[0]>0&&n.every(v=>v===n[0]))masks.push(S);
}
const got=new Set(), want=new Set(["511:511"]);
for(const S of masks)for(const T of masks)
 if(S.every(x=>T.filter(y=>mod(y-x,9)<3).length===T.length/3)&&
    T.every(y=>S.filter(x=>mod(y-x,9)<3).length===S.length/3))
  got.add(code(S)+":"+code(T));
for(const h of range)want.add(code(rotate([0,2,4],h))+":"+code(rotate([1,3,5],h)));
if(masks.length!==55||got.size!==10||[...got].some(x=>!want.has(x)))throw Error("mask list");
return [...got];
~~~

The proper compatibility graph is consequently one directed nine-cycle on rotations of $S$. It admits a two-step path but no forward triangle. So if every pair of fiber blocks in a three-fiber subcarrier can independently select either bit, no phase-complete proper restriction of all three can keep **every** bit invisible to the constants in the exact sense above.

## Product along a path and why the baseline matters

For any proper compatible pair with $T=S+1$, the positive entries of $C_0$ match $x$ to $x+1$ and those of $C_1$ match $x$ to the unique vertex of the same phase. The marked wave $w_x=\omega^x$ still makes sense with one vertex per phase. The two outgoing eigenvalues on the source and target wave basis are $2\omega$ and $2$, since the all-minus baseline kills the wave. Both blocks and both return blocks preserve the constants and their complementary wave pair. In particular the zero block has **stopped being zero** on the chosen wave: this is an actual obstruction to simply reusing the original scalar correction for off-diagonal blocks.

Use three banks masked by $S,S+1,S+2$ respectively. The only variable blocks are the first-to-middle and middle-to-last ones; keep every other entry, including internal fiber arcs, as in the original carrier. Let $A(U,V)$ be the skew adjacency of its induced tournament and form $D=A(U,V)-A(0,0)$ with the same masks. This cancels all the fixed blocks even when they do not preserve the wave. Put $d=2(1-\omega)$. On the marked wave, $D$ has forward blocks $dU,dV$ and reverse blocks $-\bar d U^{\mathsf T},-\bar d V^{\mathsf T}$. Its square from first to last is exactly $d^2UV$. On the direct sum of fiber-constant lines $D$ is zero, so that entire block of the variable signal is still invisible. This is a difference of two tournament operators and not the raw skew adjacency of a new tournament. The same calculation works after adjoining a primitive cube root over a field of characteristic other than two or three.

This separates three notions that need not descend together: actual induced subtournaments, invariance of the original single-operator decoding, and recovery of matrix composition after a known change of origin. No absolute-base claim is made.
