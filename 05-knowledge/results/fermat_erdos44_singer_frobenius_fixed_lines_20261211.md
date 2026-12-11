# Singer charts through the identity: exact Frobenius strides and Sidon extensions

S283, Dec 11, 2026. Motivated by [the five-mark obstruction to single classical charts](https://github.com/eliottcassidy2000/math/commit/3291db7d6b35ba697f8c12b18c50f453c586304a) and [the quadratic Bose trace-line construction](fermat_erdos44_all_prime_trace_line_sidon_families_20261211.md). The projective cubic [Singer construction](https://doi.org/10.1090/S0002-9947-1938-1501951-4) has a different fixed-characteristic rule.

Let \(q=p^r\), \(P=p^e\), \(h=\gcd(r,e)\), \(Q=p^h\). On the projective plane of \(\mathbf F_{q^3}\) over \(\mathbf F_q\), consider the \(P\)-Frobenius map and the projective point \([1]\). The exact number of invariant lines through \([1]\) is
\[
 \begin{cases}
 Q+1,&3\mid e/h,\\
 1,&3\nmid e/h,\ p=3,\\
 2,&3\nmid e/h,\ Q\equiv1\pmod3,\\
 0,&3\nmid e/h,\ Q\equiv2\pmod3.
 \end{cases}
\]
In the first case all lines come from the trace-zero normals over the cubic subfield above \(\mathbf F_Q\). In the two-line case the normals have projective order three.

**Application.** Whenever the count is positive along an infinite sequence of \(q\) for fixed \(p,e\), every finite subset of \(\{0,1,P,P^2,\ldots\}\), with any fixed dilation, translation, or reflection, admits near-optimal Sidon extensions in single Singer boards along that sequence. For \(p\equiv1\bmod3\) or \(p=3\), stride \(e=1\) works for every large \(q=p^r\). For \(p\equiv2\bmod3\), stride 2 works at even \(r\), but stride 1 is impossible at *every* \(r\): a chart in characteristic \(p\) containing the three exponents \(0,1,p\) would already force a forbidden invariant line. At odd \(r\) in this case, the least possible stride is \(3^{1+\nu_3(r)}\). In particular stride 3 works along odd \(r\) prime to 3. These are restricted constructions and obstructions, not a solution to [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44).

## Count the lines by their normal classes

Write \(N=q^2+q+1\), and write a projective line as the kernel of \(z\mapsto\operatorname{Tr}_{q^3/q}(\beta z)\) for some nonzero \(\beta\), unique up to base scalars by trace nondegeneracy. It contains \([1]\) precisely if \(\operatorname{Tr}(\beta)=0\). It is \(P\)-Frobenius invariant precisely if the projective normal class \([\beta]\) is fixed by exponent \(P\), by the trace identity
\(\operatorname{Tr}(\beta z^P)=\operatorname{Tr}(\beta^{1/P}z)^P\).
The group \(\mathbf F_{q^3}^\times/\mathbf F_q^\times\) is cyclic of order \(N\), so the fixed normal subgroup has order \(\gcd(P-1,N)\).

If \(3\nmid e/h\), then \(\gcd(P-1,q^3-1)=Q-1\), and the subgroup order is \(\gcd(Q-1,3)\). Its identity normal has trace three, hence qualifies just in characteristic 3. When \(Q\equiv1\bmod3\), the two nonidentity elements of order three both qualify. Indeed \(\beta^3\in\mathbf F_q^\times\) forces \(\beta^q/\beta\) to be a cube root of unity; it cannot be 1 for a nonidentity normal class, and the trace is therefore zero.

If \(3\mid e/h\), \(r/h\) is prime to 3. Then \(\gcd(P-1,q^3-1)=Q^3-1\), and \(Q^2+Q+1\mid N\) since the \(Q\)-power residue exponent \(r/h\) is 1 or 2 modulo 3. No extra factor from \(Q-1\) can enlarge the gcd: the only possible such prime is 3, and when \(Q\equiv1\bmod3\) both \(N\) and \(Q^2+Q+1\) have 3-adic valuation exactly one. Thus the fixed subgroup has order \(Q^2+Q+1\), precisely the image of \(\mathbf F_{Q^3}^\times\) in the projective group (its intersection with the base multiplicative group is \(\mathbf F_Q^\times\)). For a normal there, the two relative traces agree because \(q\)-Frobenius permutes the other two \(Q\)-conjugates. Trace zero therefore selects \(Q+1\) projective classes.

For the least stride when \(p\equiv2\bmod3\), \(r\) even gives \(e=2\) and no \(e=1\). At odd \(r\) every \(h\mid r\) is odd, so the only successful case is \(3\mid e/\gcd(e,r)\), whose least positive \(e\) is \(3^{1+\nu_3(r)}\).

## The marked Singer board and its dilation

For any projective line \(L\), its points form a perfect difference set \(D\) in the projective multiplicative group. Every nonidentity translate is a distinct projective line: a multiplier preserving the corresponding two-dimensional subspace would generate the cubic extension and force the subspace to be a module over the whole field. Distinct lines intersect in one point. Thus each nonidentity quotient of elements of \(D\) occurs once, and the nontrivial character sums have magnitude exactly \(\sqrt q\), by squaring and summing over the quotients.

For a fixed dilation \(g\), set \(d=\gcd(g,N)\). Using the character expansion of subgroup indicators and ordinary Möbius inversion gives
\[
 \#\{u\in D:\operatorname{ord}(u)=N/d\}
 = (q+1)\frac{\varphi(N/d)}{N}
      +O\!\bigl(\sqrt q\,2^{\omega(N/d)}\bigr).
\]
This is positive for all large \(q\), since the main term is \(q^{1-o(1)}\) at fixed \(g\). The chosen \(u\) is a \(g\)-th power of some generator \(\alpha\) of the projective multiplicative group (solve the exponent equation modulo \(N/d\), then lift a unit to modulus \(N\)). Frobenius invariance puts \(u,u^P,u^{P^2},\ldots\) on \(L\), and \([1]\in L\) gives the exponent zero. Hence the difference set written in \(\alpha\)-exponents contains all required marks. Its cyclic difference uniqueness implies the ordinary integer Sidon property after taking representatives in \([1,N]\), and deleting only unprescribed elements at or below the original cutoff loses \(O_A(1)\) points.

Conversely, if a chart in the fixed characteristic contains \(0,g,gP\) after normalization, its line must be \(\operatorname{span}_{\mathbf F_q}(1,u)\) with \(u=\alpha^g\) nonidentity for large \(q\). The two distinct projective points \([1],[u^P]\) in this line span its \(P\)-Frobenius image, so that image is the line itself. Thus the zero cases in the table are actual three-mark obstructions, not merely failure of a sufficient construction.

## Finite replay

The elementary field constructor is adapted from the [five-mark obstruction replay](https://github.com/eliottcassidy2000/math/commit/3291db7d6b35ba697f8c12b18c50f453c586304a). The appended test audits every projective normal at seven small base fields and strides 1 through 8, checking both the exact invariant-line count and the difference set whenever a line qualifies.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function field(p,m){
 const N=p**m,R=N-1,m0=(x)=>(x%p+p)%p;
 const digs=(x,k=m)=>Array.from({length:k},(_,i)=>Math.floor(x/p**i)%p);
 const pack=v=>v.reduce((s,t,i)=>s+m0(t)*p**i,0);
 const add=(x,y)=>pack(digs(x).map((t,i)=>t+digs(y)[i]));
 const sub=(x,y)=>pack(digs(x).map((t,i)=>t-digs(y)[i]));
 for(let f=1;f<N;f++)if(f%p){
  const F=digs(f);
  function times(x,y){const X=digs(x),Y=digs(y),C=Array(2*m-1).fill(0);
   for(let i=0;i<m;i++)for(let j=0;j<m;j++)C[i+j]+=X[i]*Y[j];
   for(let i=2*m-2;i>=m;i--)for(let j=0;j<m;j++)C[i-m+j]-=m0(C[i])*F[j];
   return pack(C.slice(0,m));
  }
  const g=p,powers=[1],seen=new Set([1]);let z=1;
  for(let i=1;i<R;i++){z=times(z,g);if(z===0||seen.has(z))break;seen.add(z);powers.push(z);}
  if(powers.length!==R||times(z,g)!==1)continue;
  const log=new Int32Array(N).fill(-1);powers.forEach((u,i)=>log[u]=i);
  const pow=(x,e)=>x===0?0:powers[(log[x]*e)%R];
  return {N,R,powers,pow,add,sub,times};
 }throw Error("field");
}
for(const [p,r] of [[2,1],[2,2],[2,3],[3,1],[3,2],[5,1],[7,1]]){
 const q=p**r,{R,powers,pow,add,times}=field(p,3*r),N=q*q+q+1;
 const Tr=u=>add(add(u,pow(u,q)),pow(u,q*q));
 const row=[];
 for(let e=1;e<=8;e++){
  const P=p**e,h=gcd(e,r),Q=p**h;
  const wanted=e/h%3===0?Q+1:p===3?1:Q%3===1?2:0;
  let count=0, primitive=[];
  for(let k=0;k<N;k++)if((k*(P-1))%N===0&&Tr(powers[k])===0){
   count++;
   const D=Array.from({length:N},(_,j)=>j).filter(j=>Tr(times(powers[k],powers[j]))===0);
   if(D.length!==q+1||D.some(j=>!D.includes((j*P)%N)))throw Error("non-invariant Singer line");
   const dif=new Set();for(const u of D)for(const v of D)if(u!==v)dif.add((u-v+N)%N);
   if(dif.size!==N-1)throw Error("not a Singer difference set");
   primitive.push(D.filter(j=>gcd(j,N)===1).length);
  }
  if(count!==wanted)throw Error("normal count "+[p,r,e,wanted,count]);
  row.push([e,count,primitive]);
 }
 console.log({p,r,row});
}

~~~
