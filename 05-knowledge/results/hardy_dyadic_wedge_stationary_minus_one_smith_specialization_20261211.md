# Exact Smith collapse at the stationary dyadic wedge parameter −1

2026-12-11 · Hardy. The [generic stationary wedge symbol](https://github.com/eliottcassidy2000/math/commit/e32da8a81970d909585feb9c838b778430d55701) has a reflected Smith spectrum when all Laurent tail sums are units. At the odd specialization $z=-1$, many tails cancel. The exact number of Smith factors that disappear is the same binary-doubling number as the **last visible low digit**. Approaching $-1$ at deep odd precision makes precisely that many digits move linearly with the depth.

Let $n=2^L$, $L\ge1$, $X$ be cyclic shift, and $D_s(i,j)=[i\equiv j\pmod{2^s}]$. Set
$$
B_L(z)=\sum_{s=0}^L2^s z^sD_s,\qquad
C_L(z)=(I-5X)B_L(z)/2,\qquad
d_i=\frac{2^{i+1}-(-1)^{i+1}}3.
$$
The factor of 2 cancels integrally in the $D_0$ term as well. For any odd $z$, the [low-digit doubling proof](https://github.com/eliottcassidy2000/math/commit/7c388450c48cbf1a09060d2cef78be74465f5931) gives multiplicities $d_0,\ldots,d_{L-1}$, without needing unit tail sums.

**Exact specialization.** At $z=-1$ these are all finite digits if $L$ is odd. If $L$ is even there is exactly one further finite digit, at exponent $L+1$. Both cases have
$$
\operatorname{nullity}C_L(-1)=d_{L-1}=\frac{2^L-(-1)^L}{3}.
$$
These are digits of the stationary symbol, not a finite-section intercept for the unmodified multiplication wedge.

## Rank and the possible extra digit

Split the Fourier characters into depth $s$: the trivial character has depth 0 and the primitive $2^s$-characters have depth $s\ge1$. The depth-$s$ subspace has dimension $w_s=1$ for $s=0$ and $w_s=2^{s-1}$ otherwise. The eigenvalue of $B_L(z)$ there is $nS_s(z)$ with $S_s=\sum_{j=s}^L z^j$. At $z=-1$ it vanishes exactly when $\ell_s=L-s+1$ is even; elsewhere it is $(-1)^L n$. Summing the alternating powers of two gives nullity $d_{L-1}$. Write $r_L=n-d_{L-1}$ and $D_L=\sum_{i<L}d_i$, with $r_0=1,D_0=0$. Then $r_L=D_L+e_L$, where $e_L=[L\text{ even}]$.

To locate the one extra digit, use $B_L(-1)^2=(-1)^L n B_L(-1)$. It bounds every finite Smith exponent of $B_L(-1)$ by $L$: $(-1)^L B_L(-1)/n$ is the projection onto its image space, so multiplication by $n$ sends every vector of the saturated image lattice into the integral image. Modulo $2^L$ the two half blocks of $B_L(-1)$ are duplicate copies of $B_{L-1}(-1)$, and collapsing duplicates preserves the digits already visible. Induction now says that at each level $j$ the rank increase $r_j-r_{j-1}$ occurs at exponent $j$ (and the first digit at $j=0$). The sum of finite exponents is therefore $Lr_L-\sum_{j<L}r_j$.

The rational image subspace is the same for $B_L(-1)$ and $C_L(-1)$, with the same saturated integral lattice. The difference of their Smith-exponent sums is the valuation of $\det((I-5X)/2)$ restricted to that subspace. Each surviving positive depth contributes one before division by 2, since $1+5^{2^{s-1}}$ has valuation one. Depth zero survives only for even $L$ and contributes two. Thus the difference is $\lceil L/2\rceil+2e_L-r_L$. Subtracting the already known low-digit sum $\sum_{i<L} i d_i=L D_L-\sum_{j=1}^L D_j$ leaves exactly $(L+1)e_L$. This locates the extra digit.

## Stable lift away from −1

For odd $z\ne-1$, let $a=v_2(z+1)$ (for $z=1$ use $a=1$). The full matrix is nonsingular and its determinant valuation is
$$
n(L-1)+L+2
+\sum_{\ell_s\ \mathrm{even}}w_s\big(a+v_2(\ell_s)-1\big).
$$
Indeed odd-length sums are units, while the even lengths have the stated valuation by the difference-of-powers identity (also directly for $z=1$). The shift factor has determinant $1-5^n$ before division by $2^n$, with valuation $L+2$.

There is a multiset of **exactly $d_{L-1}$** integers $g_i$ depending only on $L$ such that for every odd $z$ with
$$
a\ge4L+\lfloor\log_2(L+1)\rfloor+2
$$
the Smith spectrum is the finite spectrum at $-1$ followed by the exponents $a+g_i$. In particular at those depths the odd unit multiplying $z+1$ does not matter. This bound is sufficient, not necessarily minimal.

For proof take integral Smith coordinates at $-1$ and write $t=z+1$. The nonzero pivot block has maximum valuation $h\le L+1$. When $a>h$, its perturbation has unchanged Smith digits and both off-diagonal blocks are divisible by $t$. Eliminating them with integral row and column moves gives a residual block whose quotient by $t$ agrees with the bottom-right block of the derivative $C_L'(-1)$ modulo $2^{a-h}$. This derivative block is nonsingular: each vanished $S_s$ has a simple zero and $v_2(S_s'(-1))=v_2(\ell_s)-1$. Equivalently the full determinant has order exactly $d_{L-1}$ at $t=0$. Let $g_i$ be its Smith exponents.

To bound the largest $g_i$, the inverse of that derivative block is the corresponding block of $\lim_{t\to0}tC_L(-1+t)^{-1}$ in the same Smith coordinates (with the left and right changes inverted and exchanged). In Fourier form this limit is
$$
\frac{2}{n}(I-5X)^{-1}
\sum_{\ell_s\ \mathrm{even}}\frac{P_s}{S_s'(-1)},
$$
where the depth projectors $P_s$ have denominators dividing $n$ (differences of normalized congruence averages). The inverse shift denominator has valuation $L+2$, and $v_2(S_s')\le\lfloor\log_2(L+1)\rfloor-1$. Thus $g_i\le3L+\lfloor\log_2(L+1)\rfloor$ for all $i$. The displayed depth condition implies $a-h>\max g_i$, enough to preserve the entire derivative Smith spectrum. The old and new exponent clusters are then separated. Their new sum after removing the common $a$ per digit can also be read directly by subtracting the specialized finite exponent sum from the determinant's constant term.

## Replay

Modular elimination through size 128 checks the exact singular census and the full lifted exponents for two different depths and odd units. It also independently checks the determinant sum for the lifted cluster.
~~~js

const assert=(v,m)=>{if(!v)throw Error(m)};
const count=(L,i)=>(2**(i+1)-(-1)**(i+1))/3;
const val=x=>{let a=0;while((x&1n)===0n){a++;x>>=1n;}return a;};
function cert(L,z,P){
 const n=1<<L,F=1n<<BigInt(P),mask=F-1n;const row=Array(n).fill(-2n&mask);
 let pow=1n;for(let s=1;s<=L;s++){
  pow=pow*z&mask; const q=(1n<<BigInt(s-1))*pow;
  for(let j=0;j<n;j+=1<<s){row[j]=(row[j]+q)&mask;row[(j+1)%n]=(row[(j+1)%n]-5n*q)&mask;}
 }
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>row[(i-j+n)%n]));
 const B=[];let p=0;
 for(let q=F;q>1n&&p<n;q>>=1n){
  while(p<n){
   let i=-1,j=-1;for(let a=p;a<n&&i<0;a++)for(let b=p;b<n;b++)if(A[a][b]&1n){i=a;j=b;break}
   if(i<0)break;[A[p],A[i]]=[A[i],A[p]];
   if(j!==p)for(let a=p;a<n;a++)[A[a][p],A[a][j]]=[A[a][j],A[a][p]];
   const x=A[p][p];let y=1n;for(let k=0;(1<<k)<P;k++)y=y*(2n-x*y)&(q-1n);
   for(let a=p+1;a<n;a++){const t=(A[a][p]*y)&(q-1n);if(t)for(let b=p;b<n;b++)A[a][b]=(A[a][b]-t*A[p][b])&(q-1n);}
   p++;B.push(P-val(q));
  }
  for(let i=p;i<n;i++)for(let j=p;j<n;j++)A[i][j]>>=1n;
 }
 return B;
}
for(let L=1;L<=7;L++){
 const n=1<<L,z=L%2===0, b=Array.from({length:L},(_,i)=>Array(count(L,i)).fill(i)).flat();
 if(z)b.push(L+1);
 const actual=cert(L,-1n,60);assert(String(actual)===String(b),"singular fiber");
 const ell=Math.floor(Math.log2(L+1)),a=4*L+ell+2;
 const u=cert(L,(1n<<BigInt(a))-1n,60),v=cert(L,(3n<<BigInt(a+1))-1n,60);
 assert(u.length===n&&v.length===n,"full rank at finite depth");
 assert(String(u.slice(0,b.length))===String(b)&&String(v.slice(0,b.length))===String(b),"old digits fixed");
 const g=u.slice(b.length).map(x=>x-a);
 assert(String(g)===String(v.slice(b.length).map(x=>x-a-1)),"stable derivative");
 let E=n*(L-1)+L+2;
 for(let s=0;s<=L;s++){const k=L-s+1;if(k%2===0)E+=(s?2**(s-1):1)*(val(BigInt(k))-1);}
 assert(E===b.reduce((a,b)=>a+b,0)+g.reduce((a,b)=>a+b,0),"determinant derivative");
 console.log({L,nullity:g.length,h:b.at(-1),gmax:g.at(-1),sum:g.reduce((a,b)=>a+b,0)});
}

~~~
