# A sharp moving palette on the good level-11 fiber at 37

**PROVED for the finite torsion reads stated here.** On the elliptic curve \(11.a2\) over \(\mathbb F_{37}\), Frobenius-invariant binary tournament charts exist, but **no number** of them detects all progression directions on \(E[7^r]\). A family of binary charts which Frobenius may *permute* restores detection: exactly four charts are necessary and sufficient, at **every** \(7\)-power depth. The corresponding minimum abstract reversal palette has ten states. This is a good-reduction complement to the [local Tate clock at 11](fermat_progression_tate_inertia_frobenius_erdos_20261211.md), not an absolute shtuka or a new density theorem.

## 1. The good fiber and the invisible directions

The [curve \(11.a2\)](https://www.lmfdb.org/EllipticCurve/Q/11/a/2), Cremona \(11a1\), has equation \(y^2+y=x^3-x^2-10x-20\). Over \(\mathbb F_{37}\) direct enumeration gives 34 affine points and one at infinity. Thus the Frobenius polynomial on prime-to-37 torsion is \(T^2-3T+37\), which modulo seven is \((T-1)(T-2)\). The roots lift uniquely to the 7-adic integers and split the Tate module by the corresponding integral idempotents. Write them as \(\alpha,\beta\), reducing to \(1,2\), respectively. Modulo 49 they are 36 and 16; \(\alpha\) generates the principal units and \(\beta\) has order \(3\cdot7^{r-1}\) at depth \(r\), by lifting the exponent.

Write \(A\) for Frobenius and \(D\) for doubling. By the [all-odd-modulus descent criterion](https://github.com/eliottcassidy2000/math/commit/bedc28de88fe2bee4a813b5b3729d5ceacc404cc), a direction \(v\) is invisible to every \(A\)-invariant binary chart precisely when \(Dv\) is in the \(A\)-orbit of \(v\). The action has odd order at all depths, so invariant skew charts exist. The invisible set here is exactly the nonzero part of the \(\beta\)-line: \(\langle\beta\rangle\) contains 2 at every depth, while a nonzero \(\alpha\)-coordinate would imply \(2=1\) after reducing the scalar action on its order-seven quotient. There are exactly \(7^r-1\) invisible directions.

There is an exact period law for the remaining directions. If the \(\alpha\)-coordinate is nonzero of order \(7^{e_x}\) and the \(\beta\)-coordinate has order \(7^{e_y}\) (put \(e_y=0\) when it is zero), the doubling period modulo Frobenius is
\[
                       3\cdot7^{\max(0,\min(e_x,e_y)-1)}.
\]
Indeed a return requires the doubling power to be a multiple of three. When both coordinates are nonzero, the Frobenius power must also be a multiple of three. Normalize logarithms in the principal unit cyclic groups by the generator \(2^3=8\). The logs of \(\alpha^3,\beta^3\) are units differing by a unit: their first \(7\)-adic digits are 1 and 4, as checked modulo 49. For powers \(D^{3d}\) and \(A^{3i}\) to agree on the direction, \(d\) must equal those two log multiples of \(i\) respectively modulo \(7^{e_x-1}\) and \(7^{e_y-1}\). The common lower digits force \(d\) to be divisible by \(7^{\min(e_x,e_y)-1}\); that condition suffices by solving the longer congruence. For \(e_y=0\) there is only one congruence. All these periods are odd, and negation pairs different cycles. Thus a single optimum invariant chart on \(E[7]\) hits \(28\) of 48 directions and a pair hits \(42\).

## 2. Minimum base extension without moving the charts

For a finite odd torsion modulus prime to the field characteristic, consider each torsion prime \(\ell\), and each Frobenius eigenvalue on \(E[\ell]\) in its finite splitting field. Let \(t\) be its order and \(d=\operatorname{ord}_\ell(2)\). A base extension of degree \(e\) admits a complete pair of invariant binary charts exactly when:

1. the two-part of every \(t\) divides \(e\);
2. \(d\nmid t/\gcd(t,e)\) for every eigenvalue.

Indeed the kernels of reduction to prime torsion are odd-order congruence groups, as are the unipotent factors at those primes. Condition 1 is precisely the odd-order existence test. In a finite field multiplicative group, the powers of an eigenvalue of order \(t/\gcd(t,e)\) contain 2 exactly when condition 2 fails. That is equivalent to a nonzero kernel of \(A^{ei}-2I\) on some prime torsion for some \(i\). A collision at higher torsion can be multiplied down to one at prime order, so no new condition appears at higher powers. The [paired-cycle criterion](https://github.com/eliottcassidy2000/math/commit/bedc28de88fe2bee4a813b5b3729d5ceacc404cc) then gives sufficiency.

For the least degree, start with the lcm of the required two-parts. For every clause with \(d\mid t\), pick a prime \(p\mid d\) and require \(p^{v_p(t)-v_p(d)+1}\mid e\). Minimize the lcm over all these choices. For the fiber at 37 this simply says \(3\mid e\), at every \(7\)-power depth. At depth one over \(\mathbb F_{37^3}\), a single optimum hits 32 directions and two hit all 48.

## 3. Four literal charts, or ten palette states, over the original field

A moving family is a finite set of ordinary skew sign charts closed under pullback by \(A\). The read says a progression is visible when **at least one** chart has opposite signs at \(v\) and \(Dv\). Frobenius permutes the charts, so this read is invariant; a single chart need not be invariant.

**Lower bound.** At every depth the restriction to the embedded \(E[7]\) contains the two lines above. Coverage on the invisible line needs a nontrivial action of the order-three permutation on the restricted chart family. If the original family has at most three charts, any such action must be a single three-cycle (possibly after restricting and deleting duplicate charts). On the fixed line all three restrictions then agree pointwise. One binary sign chart cannot alternate all the way around an odd doubling cycle there. So at least four charts are required.

**Construction.** Start with two \(A\)-invariant charts that together cover every visible direction. Leave their values alone there. Keep the second chart invariant everywhere. On each invisible \(A\)-orbit, pass temporarily to its \(A^3\)-orbits. There are exactly three of them, cyclically permuted by \(A\): if \(A\) fixed such a suborbit, then \(Dv\) would still lie in the \(A^3\)-orbit, contrary to the extension criterion. Also \(D\) moves by one or two positions in that three-cycle. Give the first chart a pattern with one plus and two minuses on those suborbits; on the opposite \(A\)-orbit use its negative. The three \(A\)-translates of that chart now detect every invisible step, and together with the stationary second chart detect all steps. Outside the invisible sector the translates still coincide. This proves sharpness at all depths.

For an abstract palette let \(\iota\) be fixed-point-free reversal, \(\tau\) the Frobenius permutation commuting with it, and require \(c(-v)=\iota c(v)\), \(c(Av)=\tau c(v)\). Visibility here means \(c(Dv)\ne c(v)\). On the invisible order-seven line it requires a three-cycle of states under \(\tau\) plus its disjoint reverse three-cycle. On the fixed order-seven line it requires at least three \(\tau\)-fixed states to properly color a length-three doubling cycle; fixed-point-free reversal forces at least four. Thus ten states are necessary. The four literal charts above use at most ten evaluation vectors: four stationary patterns \((a,a,a,b)\) outside the invisible sector; inside it, choose the one-plus pattern on an orbit where the stationary chart is plus, and negate the entire vector on the opposite orbit. This uses exactly six moving vectors. The lower bound forces all ten states to occur.

**What has not been restored.** If on a blind direction one insists on the stronger predicate \(c(Dv)=\iota(c(v))\), no such moving palette can repair it: \(Dv=A^iv\) would make the odd-order map \(\tau^i\) act by reversal on this state, contradicting fixed-point-free reversal. The ten-state inequality read is precisely the invariant union of four transported binary tests, not a new single binary tournament over the base field.

## Exact replay

The Node.js script counts the curve points and computes the actual lifted Frobenius eigenvalues and orbits at levels 7, 49 and 343. It checks all nonzero directions, the four chart coordinates, Frobenius and reversal on the ten states, and the invariant binary coverage independently.

```js
const mod=(a,n)=>(a%n+n)%n;
let pointCount=1;
for(let x=0;x<37;x++)for(let y=0;y<37;y++)
  if(!mod(y*y+y-x*x*x+x*x+10*x+20,37)) pointCount++;
if(pointCount!==35)throw Error("elliptic trace");
const output=[];
for(let r=1;r<=3;r++){
  const n=7**r,N=n*n,alpha=Array.from({length:n},(_,x)=>x)
    .find(x=>x%7===1&&!mod(x*x-3*x+37,n)),beta=mod(3-alpha,n);
  const map=(v,a,b)=>mod(a*(v%n),n)+n*mod(b*Math.floor(v/n),n);
  const F=v=>map(v,alpha,beta), F3=v=>F(F(F(v))), D=v=>map(v,2,2), neg=v=>map(v,-1,-1);
  function quotient(T){
    const ar=new Int32Array(N).fill(-1);
    for(let x=1;x<N;x++)if(ar[x]<0){
      let v=x;do{ar[v]=x;v=T(v)}while(v!==x);
    }
    return ar;
  }
  const Q=quotient(F), Q3=quotient(F3), s=new Int8Array(N), t=new Int8Array(N);
  let blind=0,baseHits=0,baseUnion=0;
  for(let x=1;x<N;x++)if(!s[Q[x]]){
    const u=Q[x];let w=u,i=0;
    do{
      const a=i%2?-1:1;s[w]=a;t[w]=i===0?a:-a;
      s[Q[neg(w)]]=-a;t[Q[neg(w)]]=-t[w];
      w=Q[D(w)];i++;
    }while(w!==u);
    if(i%2!==1)throw Error("negative paired odd-cycle case");
  }
  for(let x=1;x<N;x++){
    const y=Q[D(x)],u=Q[x];if(y===u)blind++;
    if(s[u]!==s[y])baseHits++;
    if(s[u]!==s[y]||t[u]!==t[y])baseUnion++;
  }
  const move=new Int8Array(N);
  for(let x=1;x<N;x++)if(!move[Q3[x]]){
    if(Q[D(x)]!==Q[x]){
      move[Q3[x]]=s[Q[x]];
      move[Q3[neg(x)]]=-s[Q[x]];
    }else{
      let z=x;const set=new Set();
      for(let i=0;i<3;i++){
        if(set.has(Q3[z]))throw Error("blind sector lost its moving 3-cycle");
        set.add(Q3[z]);
        const e=(i===0?1:-1)*t[Q[x]];
        move[Q3[z]]=e;move[Q3[neg(z)]]=-e;z=F(z);
      }
    }
  }
  const c=x=>[move[Q3[x]],move[Q3[F(x)]],move[Q3[F(F(x))]],t[Q[x]]];
  const key=a=>a.join(),used=new Set(),fixed=new Set();
  for(let x=1;x<N;x++){
    const a=c(x),b=c(F(x)),v=c(neg(x));
    if(key(b)!==key([a[1],a[2],a[0],a[3]])||key(v)!==key(a.map(j=>-j))||
       key(a)===key(c(D(x)))||a.includes(0))throw Error("moving palette");
    used.add(key(a));if(key(a)===key(b))fixed.add(key(a));
  }
  if(used.size!==10||fixed.size!==4)throw Error("bad state count");
  output.push({r,alpha,beta,blind,baseHits,baseUnion,states:used.size});
}
console.log({pointCount,output});
```
