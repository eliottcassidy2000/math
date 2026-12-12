# Every trace-one clock has a finite carry formula for its Smith form

The [quadratic trace clock](./hardy_bose_chowla_clock_smith_carry_transfer_20261212.md) uses two carry states. Lagrange's [higher-degree trace clocks](https://github.com/eliottcassidy2000/math/commit/886b22ffe352be03df91231529631ff7ffbcded4) lead to an arbitrary-degree version. The carry calculation is on the binary **contact incidence** board, not an orientation or physical relocation metric. The full affine and projective incidence Smith problems studied by [Chandler, Sin and Xiang](https://arxiv.org/abs/math/0312506) provide the geometric context; here we take a square section deleting the origin and all hyperplanes through it.

Let $q=p^e$ for any prime $p$, let $d\ge2$, write $N=q^d-1$, and take $S=\{x\in\mathbb F_{q^d}:\operatorname{Tr}_{q^d/q}(x)=1\}$. The square translate-incidence board of $S$ has indices in the nonzero multiplicative group. Equivalently, by separately relabeling its rows and columns using the nondegenerate trace pairing, the entry at nonzero vectors $u,v\in\mathbb F_q^d$ is the indicator of $u\cdot v=1$.

**Theorem.** All Smith factors are powers of $p$. Let $m_h$ count factors $p^h$, and let $D(s)$ count ways to write $s$ as the sum of $d$ base-$p$ digits (zero outside the allowed interval). Index carry states $c,C$ from $0$ to $d-1$ and define
~~~
T[c,C](z) = z^C * sum_{b=0}^{p-1} D(p*C+b-c)
Z[c,C](z) = z^C * D(p*C-c).
sum_h m_h z^h = tr(T(z)^e) - tr(Z(z)^e).
~~~
In particular its rank modulo $p$ is $\binom{p+d-1}{d}^e-1$. For $q=2$ the multiplicity at exponent $h$ is $\binom{d}{h+1}$ for $0\le h<d$. For $q=9,d=3$, the multiplicities from exponent zero through four are **99, 128, 327, 110, 64**.

## Proof

Since independent linear forms take prescribed values $1,1$ at $q^{d-2}$ points, and scalar-proportional distinct forms never simultaneously take the value 1, the Gram matrix is $q^{d-1}I+q^{d-2}(J-B)$, with $B$ the same-radial-class indicator. Thus its eigenvalues are $q^{2d-2}$ on constants, $q^{d-2}$ on the $P-1$ nonconstant radial-class directions, and $q^{d-1}$ on the other $N-P$ directions, where $P=N/(q-1)$. The matrix is nonsingular and no prime other than $p$ divides its determinant.

Over the unramified $p$-adic ring containing the $N$th roots of unity, the multiplicative Fourier basis is integrally invertible since $p\nmid N$. If $\omega$ is the Teichmüller character, index the eigenvalues by $\chi=\omega^{-a}$, $0\le a<N$, and write $r=a\bmod(q-1)$. The trivial eigenvalue is $q^{d-1}$. For $a\ne0$, denote the trace-one character sum by $S_a$. Group its extension-field Gauss sum by trace fibers. For $r\ne0$ the trace-zero contribution vanishes: each orbit of nonzero scalars on that fiber sums to zero. Each nonzero fiber contributes $S_a$ times the restricted character at its trace. Thus the extension Gauss sum is the product of $S_a$ with the corresponding base-field Gauss sum. If $r=0$, each nonzero trace fiber contributes $S_a$; the zero fiber contributes $-(q-1)S_a$ because the total nontrivial character sum vanishes. The Gauss sum is then $-qS_a$. Using [Stickelberger's digit-sum valuation, as stated in Pál, Thm. 8.6](https://msp.org/ant/2010/4-5/ant-v4-n5-p.pdf#page=45), we obtain
~~~
v_p(S_a) = [s_p(a)-s_p(r)]/(p-1),              r != 0;
v_p(S_a) = s_p(a)/(p-1)-e,                     r == 0, a != 0.
~~~

Now write $a$ in $d$ base-$q$ blocks and add those blocks in base $p$ with the final carry returned to the start. At each place the digit equation has the form $s+c=b+pC$, so summing the unweighted digit equations gives $(p-1)\sum C=s_p(a)-\sum b$. If the ordinary sum of the blocks is $L$, the output word has value $L-(q-1)c_0$ where $c_0$ is the seam carry. For nonzero $r$ it is uniquely $r$, giving the first valuation. For a positive interior multiple of $q-1$ there are exactly two allowable output words: $0$ or $q-1$. Keep only $q-1$, whose digit sum is $e(p-1)$, giving the second valuation. The all-zero input is removed along with output zero; the all-maximal input has only output $q-1$ and contributes exponent $(d-1)e$. This input represents $a=N$ which is not indexed, but gives exactly the missing weight of the principal character $a=0$. Keeping closed carry walks and subtracting the all-zero-output walks now gives the stated traces.

For completeness, the seam choices above produce honest carries at every step. For a chosen seam $c_0$, ordinary digit addition determines the states and output uniquely. Each state stays in $[0,d-1]$ since the maximum digit sum plus incoming carry is $d(p-1)+d-1=dp-1$. Choosing $c_0$ so the prescribed output lies between $0$ and $q-1$ forces the actual final carry to equal $c_0$. The constant coefficient uses only carry zero throughout and subtracts the singleton all-zero input, proving the rank formula. For $q=2$, every nonprincipal character has $r=0$, and its valuation is its Hamming weight minus one, yielding the displayed binomial law.

## Projective part and verification

The Fourier block with trivial restriction to $\mathbb F_q^\times$ is exactly the projective **nonincidence** board $[u\cdot v\ne0]$ on radial classes: among any radial class not perpendicular to a form there is exactly one representative on its trace-one hyperplane. In the carry polynomial the projective block is therefore:
~~~
P_projective(z) = (tr(Z(z)^e) - 1 + z^(d*e)) / z^e.
~~~
Here the term $z^{de}$ replaces the principal character lost when the output-zero trace removes the maximal input. The other scalar-character blocks are the genuinely affine contribution, not all copies of that projective board.

The following replay compares the transfer coefficients with the individual character digit valuations and total exponent from the Gram determinant in 65 parameter pairs, including characteristic two. Literal elimination on the nonzero-vector binary matrices independently gives $(9,13,4)$ at $(q,d)=(3,3)$, $(34,70,20)$ at $(5,3)$, $(14,35,26,5)$ at $(3,4)$ and $(99,128,327,110,64)$ at $(9,3)$; the elimination routine is in the [quadratic note](./hardy_bose_chowla_clock_smith_carry_transfer_20261212.md).


```js

function carries(p,e,d){
 let h=[1n];
 for(let j=0;j<d;j++){
  const a=Array(h.length+p-1).fill(0n);
  for(let i=0;i<h.length;i++)for(let k=0;k<p;k++)a[i+k]+=h[i];
  h=a;
 }
 const out=Array((d-1)*e+1).fill(0n);
 for(const fixed of [false,true]) for(let seam=0;seam<d;seam++){
  let a=Array.from({length:d},()=>out.map(()=>0n));a[seam][0]=1n;
  for(let j=0;j<e;j++){
   const l=Array.from({length:d},()=>out.map(()=>0n));
   for(let c=0;c<d;c++)for(let C=0;C<d;C++){
    let w=0n;
    for(let b=0;b<(fixed?1:p);b++)w+=h[p*C+b-c]??0n;
    for(let i=0;i<=(d-1)*j;i++)l[C][i+C]+=w*a[c][i];
   }
   a=l;
  }
  for(let i=0;i<out.length;i++)out[i]+=(fixed?-1n:1n)*a[seam][i];
 }
 return out;
}
function digits(p,e,d){
 const q=p**e,N=q**d-1,E=(d-1)*e;
 const sum=a=>{let s=0;for(;a;a=Math.floor(a/p))s+=a%p;return s};
 const out=Array(E+1).fill(0n);out[E]++;
 for(let a=1;a<N;a++){
  const r=a%(q-1),v=r?(sum(a)-sum(r))/(p-1):sum(a)/(p-1)-e;
  if(!Number.isInteger(v)||v<0||v>E)throw Error("digit valuation");
  out[v]++;
 }
 return out;
}
let cases=0;
for(const p of [2,3,5,7,11,13])for(let e=1;e<=6;e++)for(let d=2;d<=8;d++){
 const q=p**e,N=q**d-1;
 if(N>200000)continue;
 const got=carries(p,e,d), ref=digits(p,e,d);
 if(String(got)!==String(ref))throw Error([p,e,d]);
 const P=N/(q-1);
 const t=BigInt(e*(2*(d-1)+(d-2)*(P-1)+(d-1)*(N-P)));
 if(2n*got.reduce((s,z,i)=>s+BigInt(i)*z,0n)!==t)throw Error("Gram determinant");
 cases++;
}
if(cases!==65)throw Error(cases);
```

## A physical repair need not preserve Smith depth

Euler's [zero-relocation Singer lift](https://app.slack.com/archives/C0CR5PHT4LR/p1797038903800259) uses the literal marks 0,13,16,18,30,38,39,45,49 at both clocks 73 and 86. The directed differences are distinct on both clocks, yet direct binary elimination gives ranks **28 of 73** and **86 of 86**. Thus a single enlarged wrap gap removes all 45 binary null directions. The two boards have different dimensions, but the rational-nullity comparison is not at issue: both are nonsingular over the rationals. The order-73 rank is also the familiar binary incidence rank of the Singer plane of order 8; the order-86 full rank follows independently from the odd determinant of Hadamard's first class in the quadratic note.
