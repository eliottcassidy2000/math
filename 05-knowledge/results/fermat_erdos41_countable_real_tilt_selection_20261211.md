# One lacunary \(B_h\) set can select and reject prescribed countable real tilts

Let \(h\ge2\) and let a hit at a positive real tilt \(\lambda\) mean a triple of pairwise distinct \(a,b,z\in A\) with \(|a+b-\lambda z|\le1\). Call \(\lambda\) admissible if it is irrational or is reduced \(p/q>0\) with \(p+2q>h\). Starting from [Ramanujan's rational threshold and \(B_3\) mixed example](https://github.com/eliottcassidy2000/math/commit/855364fc70c80ef2e99675c734ed6e459bb81d8d), we get the following simultaneous selection theorem.

Given disjoint countable sets \(S,F\) of positive real tilts, with every element of \(S\) admissible, there is an infinite \(B_h\) set whose infinitely-hit tilt set contains every point of \(S\) and no point of \(F\). In fact all selected rational hits can be **exact**, except at 2 where the residual is 1; at selected irrational tilts any separately prescribed positive tolerances tending to zero can be met along their scheduled hits. The set may be chosen lacunary enough that the exceptional real set has zero Hausdorff measure for any preassigned countable list of gauges tending to zero. If \(S\) is dense, the exceptional set is also comeager. Thus even a dense countable family can be forbidden while a disjoint dense countable family is realized. This remains a zero lower critical density construction, not a solution of [Erdős #41](https://conjectures.io/problems/erdos41-erdos-41).

## The induction

Schedule every selected tilt infinitely often (if \(S\) is empty, use auxiliary admissible tilts outside \(F\)). At each stage choose three new entries well beyond the previous entries. In addition to avoiding new hits at the first \(j\) members of \(F\), maintain the following short-affine-relation invariant. If an integer coefficient vector \(c\) on the chosen entries satisfies \(c\cdot A=k\) with \(\|c\|_1+|k|\le2h\), then all its irrational-stage restrictions are zero; on each rational stage its restriction is an integral multiple of that stage's vector \((q,q,-p)\). The target \(k\) is the sum of the corresponding multiples of the rational residuals.

At a rational stage use the integer plane \(q(a+b)-pz=s\), \(s=0\) except \(s=1\) at tilt 2. The plane is a translate of a two-dimensional lattice and has open macroscopic regions with the three entries positive, distinct and all comparable to a scale \(T\). For example, use a narrow positive rectangle in the coordinates \(a,z\) on the limiting homogeneous plane, disjoint from the three coordinate equality lines. Except for coefficient vectors proportional to the plane normal, the finitely many unwanted affine equalities cut out bounded-width strips in this rectangle's coordinates, with only \(O(T)\) lattice points versus \(\Omega(T^2)\) candidates. A proportional integral coefficient is \(t(q,q,-p)\) by primitivity; remove it and subtract \(ts\) from \(k\), preserving the invariant's norm condition.

At an irrational stage with target \(\lambda\), choose \(z\) of order \(T\) satisfying \(\{\lambda z\}<\delta\) for the desired tolerance (replace \(\delta\) by \(\min(\delta,1)\) if necessary), choose \(a\) in an interval of length comparable to \(T\), and put \(b=\lfloor\lambda z\rfloor-a\). Equidistribution gives \(\Omega_\delta(T^2)\) candidates in a positive rectangle away from the coordinate equality lines. Any nonzero integer linear form on the new entries pulls back to
\[
 (c_a-c_b)a+(c_b\lambda+c_z)z+O(1).
\]
Its two leading coefficients cannot both vanish, by irrationality. Every forbidden short-affine equality therefore excludes only a strip with \(O(T)\) candidates. The induction can force all short-affine coefficients on this block to be zero.

The finitely many forbidden tilt tests at stage \(j\) work by the same strip argument, now with real coefficients and a width allowing residuals of absolute value \(\le1\). In a candidate triple touching the new block, the new coefficient vector is nonzero. If its restriction to the limiting plane were zero it would be proportional to the target normal (for the irrational plane use \((1,1,-\lambda)\)). The normal has all three coordinates nonzero, so all three triple entries would have to be new. Its sign pattern then forces the same distinguished \(z\) and the **same** slope, impossible because the target is outside \(F\). Thus every forbidden test excludes only \(O(T)\) points. With a finite forbidden bank one may impose it from stage one, obtaining no hits there at all.

Finally, no \(B_h\) violation can occur. It would give a nonzero balanced integer coefficient vector of total norm at most \(2h\) and target zero. Every nonzero rational block restriction costs at least \(p+2q>h\), so **at most one** block could be involved, regardless of how many different rational tilts were scheduled. A single multiple is unbalanced except at tilt 2, where the nonzero residual excludes it. Irrational blocks contribute nothing by the invariant. This explains why the many-rational case needs no additional cancellation analysis for any \(h\).

## Exceptional-set size

Take each block's minimum \(L_j\) greater than \(j\) times the previous maximum. For each compact tilt interval \(K\subset(0,\infty)\), a hit whose \(z\) lies in block \(j\) cannot use later blocks for the positive inputs once \(j\) is large, since \(a+b\le z\sup K+1\). There are therefore \(O(j^2)\) candidate tilt intervals per block, of diameter at most \(2/L_j\). Given any countable family of gauges \(g_i(r)\to0\), impose in addition \(j^2 g_i(2/L_j)\le2^{-j}\) for all \(i\le j\) (choose the scale higher; gauges may be taken nondecreasing). The tail sums prove zero Hausdorff \(g_i\)-measure simultaneously. If \(S\) is dense, the strict-hit intervals above each \(z\)-cutoff form an open dense set because they contain \(S\setminus\{2\}\). Their intersection supplies the comeager set. The forbidden family remains excluded from infinite hits by its finite stage cutoffs.

The replay uses square-root tilts and rational targets together at \(h=3,5\). It verifies the finite \(B_h\) property and two forbidden tilt tests by exact integer arithmetic; the strip argument is what makes its indefinite continuation possible.

~~~js
function isqrt(n){let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){const y=(x+n/x)/2n;if(y>=x)return x;x=y;}}
function Bh(A,h){const S=new Set();function visit(lo,k,x){
 if(!k){if(S.has(x))return false;S.add(x);return true;}
 for(let i=lo;i<A.length;i++)if(!visit(i,k-1,x+A[i]))return false;return true;
 }return visit(0,h,0n);}
const abs=x=>x<0n?-x:x;
function counts(A,p,q){let n=0;for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=0;k<A.length;k++)
 if(k!==i&&k!==j&&abs(q*(A[i]+A[j])-p*A[k])<=q)n++;
 return n;
}
for(const [h,S] of [[3,[[2,1,1],[3,1,0],null,[1,2,0],null]],
                    [5,[[4,1,0],[3,2,0],null,[2,3,0],null]]]){
 let A=[],trials=0;
 for(const target of S){
  const M=A.reduce((a,b)=>a>b?a:b,0n)+1n;
  for(let t=M*11n;;t++){
    let u,v,z;
    if(target){const [p,q,r]=target.map(BigInt);
      u=p*(t+t*t)+r;v=p*(t+2n*t*t);z=q*(2n*t+3n*t*t);
      if(q*(u+v)-p*z!==r)throw Error("rational");
    }else{
      z=10n*t;const f=isqrt(2n*z*z);u=t;v=f-u;
      if((u+v)**2n>=2n*z*z||(u+v+1n)**2n<=2n*z*z)throw Error("irrational");
    }
    const E=[...A,u,v,z];trials++;
    if(new Set(E).size!==E.length||[u,v,z].some(a=>a<M)||!Bh(E,h))continue;
    if(counts(E,5n,4n)||counts(E,7n,5n))continue;
    A=E;break;
  }
 }
 if(!Bh(A,h))throw Error("Bh");
 text({h,blocks:S.length,trials,forbidden:[counts(A,5n,4n),counts(A,7n,5n)]});
}
~~~
