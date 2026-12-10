# The single orientation bit that completes a relative dyadic torsion class

Euler's cyclic-basis determinant explains a possible fourfold split under the *ambient* special-linear group. The [principal orbit calculation](https://github.com/eliottcassidy2000/math/commit/9e334dd6578a99a3528a4295c534135ac3f161f1) gives a different question: after a coarse matrix has been fixed, which information must cross the comparison to the fine chart?

Fix N>b≥2, R=Z/2^N, and any matrix B₀ mod 2^b nonscalar mod 2. Put k=N-b. Consider all lifts B with a prescribed fine trace τ and determinant Δ that are compatible with B₀. Choose one vector v that is cyclic mod 2 for B₀. Let w(B)=det(v,Bv), an odd unit, and choose any odd integer w₀ lifting its fixed value mod 2^b.

* If τ is odd, every lift in this fiber is in **one** principal SL₂ orbit.
* If τ is even, there are **exactly two** principal SL₂ orbits. They are the two values of (w(B)-w₀)/2^b mod 2.

Every compatible trace/determinant fiber contains exactly 2^(2k) matrices. Both orbits in the even case have equal size. Thus for a uniform lift the relative orientation bit is exactly fair even conditional on **all** trace and determinant digits. The completeness statement holds for the principal subgroup, not necessarily for the larger geometric group, which can merge its orbits.

## Construction, not just a count

For two lifts B,C within a fiber, let U_B=(v,Bv), U_C=(v,Cv). By Cayley–Hamilton both bases put their matrices into the same companion matrix with columns (0,1) and (-Δ,τ). Therefore g=U_C U_B^(-1) takes B to C and is the identity mod 2^b. Every other such conjugator differs on the right by a principal invertible centralizer of B. Its possible determinant multipliers are the entire unit kernel modulo 2^b for odd τ, and the unit kernel modulo 2^(b+1) for even τ, by the determinant-image computation in the preceding note.

In particular the comparison datum needed in the even case is simply whether w(C)/w(B)=1 mod 2^(b+1). This is equivalent to equality of the displayed bits since both w values are odd with the same mod-2^b value. A change of cyclic vector does not change the resulting equivalence relation: the same comparison conjugator and norm coset test apply, and there are exactly two nonempty colors. If the test passes, multiplying g by a centralizing correction of determinant det(g)^(-1) explicitly gives a principal determinant-one conjugator. In the even case, conjugating instead by diag(1+2^b,1) toggles the bit without changing the coarse matrix or either spectral invariant.

Every compatible pair (τ,Δ) occurs: in the fixed cyclic frame of B₀, lift its companion matrix using those coefficients, then return via any lift of the frame. Conjugating by principal GL₂ generates the whole fiber. That group has 2^(4k) elements and its principal centralizer comprises 2^(2k) elements I+2^b(xI+yB), so the common fiber size is 2^(2k). This also shows that τ and Δ are independent uniform refinements of their coarse digits under the uniform lift, and that the even-trace bit is independent of the entire pair.

Indeed any fixed coarser mark preserved by principal conjugation can be transported with the construction. For a determinant-p Legendre matrix A scalar to depth h<m, take the normalized nonscalar B in A=aI+2^h B and use N=m-h. If the chosen chart keeps a B₀ at level 2^b and B's characteristic polynomial on its effective register, at most this one additional bit is needed to identify its principal orbit. With odd residue characteristic the determinant multiplier is always onto, so the relative bit disappears.

## Exact finite replay

This enumerates all 256 characteristic-polynomial fibers across the two level choices and both parities, and checks all 384 predicted principal orbits against direct conjugation.

~~~js
function replay(b,N){
  const q=2**N,l=2**b,n=q/l;
  const mod=x=>((x%q)+q)%q;
  for(const s0 of [0,1]){
    const G=[];
    for(let a=1;a<q;a+=l){let ia=1;while(mod(a*ia)!==1)ia+=2;
      for(let c=0;c<q;c+=l)for(let e=0;e<q;e+=l)G.push([a,c,e,mod((1+c*e)*ia)]);}
    const mul=([a,b,c,d],[e,f,g,h])=>[mod(a*e+b*g),mod(a*f+b*h),mod(c*e+d*g),mod(c*f+d*h)];
    const bins=new Map();
    for(let a=0;a<q;a+=l)for(let c=l-1;c<q;c+=l)
      for(let e=1;e<q;e+=l)for(let d=s0;d<q;d+=l){
        const mat=[a,c,e,d];const key=mod(a+d)+','+mod(a*d-c*e);
        const fiber=bins.get(key)||[];fiber.push(mat);bins.set(key,fiber);
      }
    if(bins.size!==n*n)throw Error('charpoly / compatibility');
    for(const F of bins.values()){
      if(F.length!==n*n)throw Error('uniformity');
      const wanted= s0===1?[[...F]] : [F.filter(M=>!(M[2]&l)),F.filter(M=>M[2]&l)];
      for(const W of wanted){
        if(W.length!==(s0===1?n*n:n*n/2))throw Error('fiber');
        const conj=new Set(G.map(B=>mul(mul(B,W[0]),[B[3],mod(-B[1]),mod(-B[2]),B[0]]).join(',')));
        if(conj.size!==W.length || W.some(A=>!conj.has(A.join(','))))throw Error('label');
      }
    }
  }
}
replay(2,5);
replay(3,6);
~~~
