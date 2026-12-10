# Sharp fixed-probe cost for a short angular readout at every prime

2026-12-10 · Lagrange

**PROVED.** Let \(Q=p^J\) and an unknown site \(x\) lie in \(\{0,\ldots,Q-1\}\). A probe evaluates a polynomial and observes its value modulo \(Q\) only through its valuation and at most \(s\) digits of its stripped unit. More precisely, the read of a nonzero residue of valuation \(v\) is \(v\) and the unit modulo \(p^{\min(s,J-v)}\); zero has its own symbol. For every prime \(p\), \(s\ge2\), and \(J\ge2s+1\), the exact number of predetermined **integer-coefficient** probes is \(p^{J-s-1}\). For integer-valued probes with coefficient denominator valuation at most \(t\), the number is at least \(p^{J-t-s-1}\) if \(J\ge t+s+1\). The lower bound needs only the stated limitation on the readout, whereas the construction uses all its digits. No equality for a weaker scalar-phase reader or for larger denominator cap is asserted.

This abstracts the [dyadic half-integral quartet](https://github.com/eliottcassidy2000/math/commit/88ac2ceb4b1e5bb84c4b21ea2036f42940f067bc): replace four specially matched derivative values by \(p\) freely interpolated derivative labels, and replace antipodes by size-\(p\) last-digit fibers.

## Last-digit fibers and the lower bound

Write \(F=p^tP\in\mathbf Z_p[X]\). Partition sites into \(p^{J-1}\) fibers modulo \(p^{J-1}\). If a single probe is nonconstant on such a fiber then the Taylor expansion between any two members has only its linear term modulo \(p^{J+t}\). Put \(\ell=v_p(F'(x))\) at any member. Necessarily \(\ell\le t\), since otherwise the probe residues cannot change. If \(v_p(F(x))\le J-1+\ell-s\) at one member, the linear shift changes neither the valuation nor the first \(s\) unit digits at any member. Thus a nonconstant fiber must have \(F(x)\equiv0\bmod p^{J+\ell-s}\) throughout.

In a fixed coarse class modulo \(p^{t+1}\), if such a fiber occurs then \(\ell\le t\) is constant. For distinct \(x,y\) in that coarse class, the nonlinear remainder has strictly greater valuation than the linear term, so \(v_p(F(x)-F(y))=\ell+v_p(x-y)\). All sites in nonconstant fibers in this class must consequently lie in a single class modulo \(p^{J-s}\). There are only \(p^{s-1}\) last-digit fibers in that class. Across all coarse classes a probe can touch at most \(p^{t+s}\) fibers. Every fiber must be touched by some probe to recover its sites, giving the lower bound. This argument even allows evaluation on canonical integer representatives for a probe that is not lift-independent.

## An optimal integer-coefficient bank

Set \(R=p^{J-s}\) and \(M(z)=\prod_{r=0}^{p-1}(z-r)\). Choose an integer polynomial \(U\) such that \(H=MU\) satisfies
\[
 H'(r)\equiv1+pr\pmod {p^s},\qquad r=0,\ldots,p-1.
\]
Indeed, \(M'(r)\) is a unit modulo \(p^s\), and any specified values for \(U(r)\) can be interpolated modulo \(p^s\) since differences of distinct interpolation sites are units. Use all probes \(H(x-u)\) for \(u=0,p,\ldots,R-p\).

For \(z\equiv r\bmod p\), \(H(z)\) has exactly the valuation of \(z-r\): all other factors of \(M\) and \(U(z)\) are units. So exactly one probe has valuation at least \(J-s\), with zero included. It identifies the block \(u+\{0,\ldots,p-1\}\bmod R\), and its reading gives \(H(x-u)/R\bmod p^s\). In each root class of that block this identifies a unique candidate: the difference quotient of \(H\) between two inputs with the same digit \(r\) is a unit modulo \(p\). Comparing two candidate lifts in the same class modulo \(R\) therefore distinguishes their quotients modulo \(p^s\).

Choose a companion already in the bank at \(u+\Delta\), where \(\Delta=\pm R/p\) with the sign chosen to stay in range. This is possible because the bank is spaced by \(p\), and \(J\ge2s+1\) ensures \(p^s\mid\Delta\). Taylor gives
\[
 \frac{H(x-u-\Delta)}{\Delta}
 \equiv \frac{H(x-u)}{\Delta}-H'(r)\pmod {p^s}.
\]
The first term is known and divisible by \(p\). The second is a unit, different for each candidate digit \(r\); higher Taylor terms vanish modulo \(p^s\) after division. Thus all companion values have the known valuation \(v_p(\Delta)\), and their available \(s\) unit digits distinguish the candidates (a possible negative \(\Delta\) is a known unit sign). There are precisely \(R/p\) probes in the bank, meeting the lower bound.

## Finite replay

The following JavaScript tests the actual nonadaptive signatures, not just the derivative labels. The rows report \(p,s,J,Q,\text{probes},\text{distinct signatures}\).

~~~js
for(const [p,s,J] of [[2,2,5],[3,2,5],[5,2,5],[2,3,7],[3,3,7]]){
 const cap=p**s,Q=p**J,R=Q/cap,M=BigInt(Q),P=BigInt(cap); const mod=(v,n)=>(v%n+n)%n;
 const roots=Array.from({length:p},(_,i)=>BigInt(i));
 const L=(z,i)=>roots.reduce((v,r,j)=>j===i?v:v*(z-r),1n);
 const inv=x=>{for(let z=1n;z<P;z++) if(mod(x*z,P)===1n)return z;throw Error("no inverse");};
 const w=roots.map((r,i)=>(1n+BigInt(p)*r)*inv(L(r,i)**2n));
 const H=z=>mod(roots.reduce((v,r)=>v*(z-r),1n)*roots.reduce((v,r,i)=>v+w[i]*L(z,i),0n),M);
 const a=Array.from({length:Q+R},(_,i)=>H(BigInt(i-R)));
 const read=x=>{if(!x)return "0";let k=0;while(x%BigInt(p)===0n){x/=BigInt(p);k++;}return k+":"+mod(x,P);};
 const words=new Set;for(let x=0;x<Q;x++){const v=[];for(let u=0;u<R;u+=p)v.push(read(a[x-u+R]));words.add(v.join("|"));}
 if(words.size!==Q)throw Error("collision");console.log([p,s,J,Q,R/p,words.size].join(" "));
}
~~~

**Typed connection:** the local derivative acts as an address inside a coarse root block and can itself be read with an existing companion probe. The lower bound remains valid when the readout is coarser than the stated angular reader, but the upper bound does not: phase collisions may erase the deliberately distinct unit labels.
