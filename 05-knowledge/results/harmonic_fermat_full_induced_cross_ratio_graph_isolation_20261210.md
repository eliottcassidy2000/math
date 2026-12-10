# All cross-chart edges in the Fermat dyadic closure

December 10, 2026. [Gauss's orbit-marked closure](harmonic_fermat_cross_ratio_orbit_graph_39_and_69_20261210.md) counted only within-fibre edges. Now **remove the orbit mark from the adjacency rule** and allow every pair of states to be tested.

**Theorem.** Invert 2 and all Fermat primes (including any unknown ones). Complete the signed dyadic unit states under \(x\mapsto1-x,1/x\). The full graph of unit differences on this closure consists of a fixed connected 69-vertex, 450-edge core and six isolated vertices for each further Fermat prime. In the core, 54 edges are internal to fibres and 396 cross between different fibres. The isolation holds in the full graph on the closure, not merely on each marked fibre; it makes no claim about non-dyadic, non-closure unit states. No Fermat-prime nonexistence follows.

## All possible comparisons with a new orbit

The two Möbius generators preserve unit differences for unit states. Thus to test an edge from the orbit of \(-U\), \(U=2^n\), \(n=2^\ell\), \(F_\ell\) a hypothetical further prime, it is enough to compare this seed with the six charts of \(-T\) in another orbit. Here \(\ell\ge6\) (the actual number \(F_5\) is composite). If both orbits are hypothetical, take \(U\) from the larger exponent. The six numerators, ignoring signs and unit denominators, are
\[
 U-T,\ TU-1,\ A=T+U+1,\ B=TU+U+1,\ C=TU+T+U,\ D=TU+T+1.
\]
These come from the charts \(-T,-1/T,T+1,(T+1)/T,T/(T+1),1/(T+1)\) in order. Any allowed prime beyond \(F_\ell\) exceeds all the numerators: \(T\le\sqrt U\) and the next Fermat number is \(U^2+1\). At \(F_\ell\) itself, \(U=-1\); none of \(U-T,TU-1,A,B,C,D\) vanishes there. For the first two each residue is \(-T-1\); for the last four the residues are \(T,-T,-1,1\).

The allowed dyadic complement tests from [the orbit calculation](harmonic_fermat_cross_ratio_orbit_graph_39_and_69_20261210.md) will be used below: \(2^d-1\) is a unit only for \(d=1,2,4,8,16,32\); \(2^d+1\) is a unit only for \(d=0,3\) and actual Fermat-prime exponents \(d=2^j\). They are consequences of the [Bang–Zsigmondy primitive-divisor theorem](https://arxiv.org/pdf/math/0409540#page=2).

### Other negative dyadic seeds \(T=2^m\)

First take \(m=2^k>0\) with \(k<\ell\), \(F_k\) prime. The first two numerators fail the minus test, since \(n-m>32\) and \(m+n>32\) (the only candidate for equality \(n-m=32\) would require the composite \(F_5\)). For \(A,B,C,D\), every smaller allowed odd prime has \(U=1\) in its residue field. At \(F_j\) with \(j<k\) also \(T=1\), so all four expressions reduce to 3. At \(j=k\), they are \(1,1,-1,-1\). At \(k<j<\ell\), they reduce to \(T+2\) or \(2T+1\), both positive and below \(F_j\). Thus only the prime 3 can divide their odd parts.

All four odd parts are \(1\bmod8\) and hence would be squares if they were pure powers of 3. For \(A=U+T+1\) and \(D=TU+T+1\), the next square above \(U\) and \(TU\), respectively, is too far away when \(T\le\sqrt U\). For \(B=(T+1)2^n+1\), use the fact that an odd square root of \(1\bmod 2^e\) has smallest positive representative other than 1 at least \(2^{e-1}-1\) for \(e\ge3\) (because one of its two adjacent even differences from \(\pm1\) has valuation 1). In particular, \(1+c2^e\) with \(0<c<2^{e-2}-1\) cannot be a square. This applies with \(e=n,c=T+1\). Finally \(C/T=(T+1)2^{n-m}+1\); when \(n=2m\) this equals \(A\), and otherwise \(n\ge4m\) so the same square test applies with \(e=n-m\). This excludes every edge between two distinct power-of-two-index negative seed orbits whenever one is new.

For the exceptional \(T=8\) (negative exponent seed \(m=3\), meaning the state \(-2^3\)), the first two again fail the minus test. The smaller Fermat divisors of \(A,B\) could only be 5 (their residue is 10); those of \(C,D\) could only be 17 (residue 17). Now \(A=U+9\) and \(B=9U+1\) are \(1\bmod8\) and lie strictly between adjacent squares, so cannot be powers of 5. \(D=8U+9\) is \(9\bmod16\), impossible for a power of 17. And \(C/8=9\cdot2^{n-3}+1=17^h\) would give \(v_2(h)=n-7\) by the elementary lifting rule \(v_2(17^h-1)=4+v_2(h)\). This contradicts \(h<n\), which follows from its size for \(n\ge64\). For the special \(T=1\) orbit there are only three different numerators \(U-1,U+2,2U+1\). The minus criterion and the two odd exponents \(n-1,n+1>3\) in the plus criterion exclude all three.

### Positive-only dyadic seed orbits \(T=2^m-1\)

Here \(m=2^k\in\{2,4,8,16,32\}\). The expressions \(A=U+2^m\) and \(B=2^{n+m}+1\) fail the plus test: \(n+m\) is not a power of two; \(n-m>3\) is not a power of two unless \(n=64,m=32\), when the needed \(F_5\) is composite.

For the remaining four expressions use \(U=1\) at all smaller Fermat primes. If \(j<k\), \(T=0\), giving \(1,-1,1,1\) for \(U-T,TU-1,C,D\). At \(j=k\), if this prime is present, \(T=-2\), giving \(3,-3,-3,-3\), none zero since \(k\ge1\). At \(k<j<\ell\) the residues are \(1-T,T-1,2T+1,2T+1\), all nonzero and of magnitude smaller than \(F_j\). Thus none of these has an allowed odd divisor. The first three are odd and exceed 1, and \(D/2^m=1+T2^{n-m}>1\) is odd. This finishes all cross-orbit cases. Gauss's within-fibre result already rules out edges within a new orbit.

## Exact core replay

For existing states write \(W=2^{32}\); reduced numerator magnitudes and denominators are at most \(W\). A pair of the same sign has cross determinant at most \(W^2\) in magnitude. A negative state is \(-T\) or \(-1/T\) with \(T\le W-1\), so the same upper bound holds for a cross-sign determinant. Since \(F_6=W^2+1\), additional inverted primes cannot change any edge inside the existing core.

    const base=[1n,2n,4n,8n,16n,256n,65536n,3n,15n,255n,65535n,4294967295n];
    const V=base.flatMap((a,i)=>(i===0? [[-1n,1n],[2n,1n],[1n,2n]] :
      [[-a,1n],[-1n,a],[a+1n,1n],[a+1n,a],[a,a+1n],[1n,a+1n]]
      ).map(([n,d])=>[n,d,i]));
    const U=[2n,3n,5n,17n,257n,65537n];
    function unit(x){if(x===0n)return false;if(x<0n)x=-x;
      for(const p of U)while(x%p===0n)x/=p;return x===1n;}
    const adj=V.map(()=>[]);let e=0,within=0;
    for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++){
      const [a,b,h]=V[i],[c,d,k]=V[j];
      if(unit(a*d-b*c)){adj[i].push(j);adj[j].push(i);e++;within+=h===k?1:0;}
    }
    const Q=[0],seen=new Set(Q);
    for(let i=0;i<Q.length;i++)for(const j of adj[Q[i]])if(!seen.has(j)){
      seen.add(j);Q.push(j);
    }
    console.log(V.length,e,within,Q.length); // 69 450 54 69

The quotient by an arbitrary choice of chart used to hide 396 existing edges. Restoring every one of them still cannot connect a hypothetical new Fermat fibre to anything in the dyadic closure.
