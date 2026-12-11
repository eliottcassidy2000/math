# Erdős #44: five marks obstruct three single cyclic Sidon constructions

**PROVED, restricted construction obstruction.** The fixed integer Sidon set
\[
  S=\{0,1,3,7,19\}
\]
does not embed in any sufficiently large single unpatched cyclic Bose–Chowla, Singer, or prime Ruzsa chart, even after cyclic affine changes of the chart. The same holds for any fixed translation, reflection, or positive dilation of \(S\). This does not obstruct other Sidon constructions or settle [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44). It is a boundary to the strategy of selecting a cyclic chart that already contains a given seed, not a deletion lower bound for arbitrary extensions.

The ten positive differences of \(S\) are \(1,2,3,4,6,7,12,16,18,19\), all distinct, which is equivalent to the strict Sidon condition including repeated summands. If one works in positive integers, use \(S+1\).

## Bose–Chowla: complementary characteristic obstructions

In the [Bose–Chowla construction](https://www.cs.umd.edu/users/gasarch/COURSES/858/S13/BoseChowla.pdf), membership of all marks means that \(u^s\), \(s\in S\), belong to one affine \(\mathbb F_q\)-line in \(\mathbb F_{q^2}\) not through zero, with \(u\) a primitive generator. A cyclic translation just scales the line and a cyclic unit multiplier changes the generator. For a fixed dilation \(g\), the effective \(u\) instead has order at least \((q^2-1)/g\); the proof only needs growing order. Reflection inverts \(u\).

For any \(u\notin\mathbb F_q\), the line through \(1,u\) contains \(u^k\) iff \(P_k(u)\in\mathbb F_q\), where \(P_k(z)=1+\dots+z^{k-1}\). The marker 3 gives \(1+u+u^2\in\mathbb F_q\), hence
\[
  (u^q-u)(u^q+u+1)=0,\qquad u^q=-1-u .
\]
Put \(w=z(z+1)\). Direct subtraction in \(\mathbb Z[z]\) gives
\[
\begin{aligned}
 P_7(z)-P_7(-1-z)&=-2(2z+1)w(w+1),\\
 P_9(z)-P_9(-1-z)&=-3(2z+1)w(w+1)^2.
\end{aligned}
\]
Outside the coefficient's exceptional characteristic, either identity plus collinearity forces \(u\in\mathbb F_q\), \(u=0\), or \(u^2+u+1=0\). The last condition gives \(u^3=1\), and cannot even give four distinct values. A base in \(\mathbb F_q\) cannot give a nonzero-avoiding affine line through distinct points \(1,u\), since their unique affine line is \(\mathbb F_q\).

Thus \(\{0,1,3,7\}\) fails in every odd characteristic and \(\{0,1,3,9\}\) fails away from characteristic 3. The complete set \(S\) contains the first configuration and the second in transformed form:
\[
   \{1,3,7,19\}=1+2\{0,1,3,9\}.
\]
In characteristic 2 divide the four field points for this second block by \(u\) and apply the second identity to \(u^2\). Multiplication preserves the admissible line property; the square has the same multiplicative order, and cannot land in \(\mathbb F_q\) unless \(u\) already did. This obstructs characteristic 2 as well. Each separate exceptional characteristic is real: the replay finds primitive bases for the 7-mark block at \(q=8\) and for the 9-mark block at \(q=9\).

## Singer: reduction modulo a cubic

In the classical [Singer construction](https://doi.org/10.1090/S0002-9947-1938-1501951-4), the powers of a generator of \(\mathbb F_{q^3}^{\times}/\mathbb F_q^\times\) that lie in one projective line give the marks. Use a representative \(u\), so the points in that line have representatives in a two-dimensional \(\mathbb F_q\)-linear space. After translation the required space contains \(1,u\) and is their linear span. Since \(u\) has degree 3 over \(\mathbb F_q\), the marker 3 gives
\[
 u^3=a u+b,\qquad a,b\in\mathbb F_q,\quad b\ne0.
\]
In the basis \(1,u,u^2\), multiplication by \(u\) sends \((A,B,C)\) to \((bC,A+aC,B)\). Iterating, the \(u^2\) coefficients of the two remaining required powers are
\[
  [u^2]\,u^7=2ab,\qquad
  [u^2]\,u^{19}=6ab^5+35a^4b^3+8a^7b .
\]
In odd characteristic the first forces \(a=0\); in characteristic 2 the second forces \(a=0\). But then \(u^3\in\mathbb F_q^\times\), so its projective order is at most 3. The generator has order \(q^2+q+1\), and any fixed dilation retains projective order at least \((q^2+q+1)/g\), a contradiction for large \(q\). Cyclic affine changes and reflection preserve the formulation.

## Prime Ruzsa: two exponents already contradict the affine relation

In the [prime Ruzsa construction](https://matwbn.icm.edu.pl/ksiazki/aa/aa65/aa6537.pdf), a row at exponent \(j\bmod p-1\) has residue \(u^j\bmod p\), with \(u\) primitive. After any cyclic affine change in \(\mathbb Z/p(p-1)\), a seed mark \(s\) must satisfy \(v^s=B+As\) in \(\mathbb F_p\) with \(A\ne0\) and \(v\) primitive: invert the unit change modulo both CRT coordinates and absorb the translation and constant power into the two affine coefficients. Including 0 and 1 implies \(B=1,A=v-1\). Including 3 forces \(1+v+v^2=3\), so \(v=-2\) as \(v\ne1\). At the mark 7 this gives \(P_7(-2)=43\), not 7 for \(p>3\). With a fixed dilation \(g\), substitute \(v^g\) and use the nonzero slope \(Ag\) for \(p\nmid g\); the same contradiction follows. This statement concerns the standard cyclic prime construction, not arbitrary generalized field families.

## Finite replay

The field constructor verifies that a power orbit contains every nonzero element of the tested quotient, certifying both the field and its generator. It checks all eligible generators on small fields, including the separate complementary Bose controls. The all-characteristic obstruction above is algebraic, not inferred from this census.

```js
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
const S=[0,1,3,7,19],diff=new Set();
for(let i=0;i<S.length;i++)for(let j=0;j<i;j++){const d=S[i]-S[j];if(diff.has(d))throw Error("Sidon");diff.add(d);}
let bose=0,singer=0,ruzsa=0,controls=[];
for(const [p,s] of [[2,3],[2,4],[3,2],[3,3],[5,1],[7,1],[11,1]]){
 const q=p**s,F=field(p,2*s),{R,powers,pow,add}=F;
 let a7=0,a9=0;
 for(let k=1;k<R;k++)if(gcd(k,R)===1){
  const u=powers[k],r=Array(20).fill(0);
  for(let j=1;j<20;j++)r[j]=add(r[j-1],pow(u,j-1));
  const pass=(T)=>T.every(j=>pow(r[j],q)===r[j]);
  if(pass(S))throw Error("Bose embedding");
  if(pass([0,1,3,7]))a7++;
  if(pass([0,1,3,9]))a9++;
  bose++;
 }
 if((p===2&&a7===0)||(p===3&&a9===0))throw Error("exceptional control");
 controls.push([q,a7,a9]);
}
for(const [p,s] of [[2,2],[2,3],[3,2],[5,1],[7,1]]){
 const q=p**s,{N,powers,pow,add,times}=field(p,3*s),C=q*q+q+1;
 const K=Array.from({length:N},(_,i)=>i).filter(x=>pow(x,q)===x);
 for(let k=1;k<C;k++)if(gcd(k,C)===1){
  const u=powers[k],span=new Set();
  for(const a of K)for(const b of K)span.add(add(a,times(b,u)));
  if(S.every(e=>span.has(pow(u,e))))throw Error("Singer embedding");
  singer++;
 }
}
for(const p of [7,11,17,23,29,31,101,251])for(let u=2;u<p;u++){
 let v=1,ord=0;do{ord++;v=v*u%p;}while(v!==1);
 if(ord!==p-1)continue;

 const pp=(g,e)=>{let z=1;while(e--)z=z*g%p;return z;};
 if(S.every(j=>(pp(u,j)-1-j*(u-1))%p===0))throw Error("Ruzsa embedding");
 ruzsa++;
}
console.log({bose,singer,ruzsa,controls});
```

Output: Bose 540, Singer 222, Ruzsa 184 generator checks. Bose exceptional control counts (q, admissible 7-block, admissible 9-block): `(8,6,0), (16,8,0), (9,0,4), (27,0,12), (5,0,0), (7,0,0), (11,0,0)`.
