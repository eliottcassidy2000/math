# All orders of the signed binary finite-difference self-filter are rigid

Let E be the forward shift on one-sided binary sequences a=(a_0,a_1,...) and set L_k=1+(E−1)^k, using integer signed finite differences, not reductions modulo 2 or absolute differences.

**Theorem, every order k.** For k=1 every binary sequence has binary L_1(a)=Ea. For even k≥2, L_k(a) is binary at every position iff a is constant. For odd k≥3, this holds iff a is constant from position 1 onward (position 0 arbitrary). Thus no non-eventually-periodic binary grammar admits any of these contracting self-filters at order ≥2. This eliminates a proposed route for generating distinct, closer positive integer Collatz rails, but does not prove that other polynomial filters fail and does not resolve Collatz.

## Spectral energy versus sparse transition support

First consider a nonconstant binary sequence of period N, with indices modulo N. Use Euclidean norm over one period and put Δ=E−I. Write d=Δa; its nonzero entries are ±1 and along consecutive positions two nonzero signs must be opposite, so <d,Ed>≤0. Let T=number of changes in the cyclic word. Then
\[
\|\Delta a\|^2=T,\qquad \|\Delta^2a\|^2=2\|d\|^2-2\langle d,Ed\rangle\ge2T.
\]
Because cyclic E is unitary, the nonnegative numbers u_j=||Δ^j a||² are moments of a positive spectral measure on [0,4] (the squared moduli |e^{2π i l/N}−1|²). In particular they are log-convex: u_j²≤u_(j−1)u_(j+1) by Cauchy–Schwarz. Since T>0, the successive ratios are nondecreasing and u_k≥2^(k−1)T for every k≥1.

If both a and L_k(a) are binary, then Δ^k a=L_k(a)−a has entries in {−1,0,1}. Its support is contained in the length-(k+1) windows with at least one change, because the coefficients of Δ^k sum to zero. Each cyclic change belongs to at most k distinct window starts (even if k≥N), so u_k≤kT. For k≥3 this contradicts 2^(k−1)>k. For k=2, L_2(a)_j=2a_j−2a_(j+1)+a_(j+2); any consecutive unequal pair makes the value outside {0,1}, immediately forcing constancy even on a one-sided word.

## From arbitrary infinite sequences to periodic and then constant tails

For fixed k, use the finite directed graph of k-bit windows. Append a bit iff the integer linear filter on that (k+1)-window is binary. Every directed cycle gives a periodic binary sequence obeying the same filter. The energy obstruction shows that only the two constant self-loops can be cycles for k≥2. An infinite path in a finite graph with no other cycles is eventually on one constant self-loop (it may leave a constant vertex once, but cannot return via a nonconstant cycle). Hence an infinite admissible sequence is eventually constant.

If there is a last transition at t, complement all bits if necessary so that a_t=1 and a_(t+1)=a_(t+2)=...=0 (the sum of coefficients of L_k is 1, so complementation preserves legality). For t≥1 the value at t−1 is
\[
(1+(-1)^k)a_{t-1}+(-1)^{k-1}k.
\]
For odd k≥3 this is k; for even k≥4 it is at most 2−k<0. Both are impossible. Therefore t=0 if any change occurs. The initial value for a=(1,0,0,...) is 1+(-1)^k, legal exactly for odd k. The already-handled k=2 case and complements give the claimed classification. No finite-order enumeration is needed for the proof.

## Relation to the near-critical ordinary Collatz grammar

For a fixed two-word shortcut grammar x_(j+1)=(2187 x_j+B_0+Δ_B a_j)/2048, every integer polynomial P(E) with P(1)=1 and binary P(E)a yields a *formal* transported integer sequence P(E)x with the same affine recursion; positivity and the actual gap fence are extra tests. The family L_k obeys L_k(2187/2048)−1=(139/2048)^k, an attractive contracting coefficient. The present theorem shows the binary closure condition itself is impossible for every non-eventually-periodic rail, at every k≥2. A hypothetically infinite positive rail cannot be eventually periodic either: an affine macro-period with multiplier >1 and positive offset has negative fixed point, and full integer iteration forces that rational fixed point. Thus the proposed L_k family cannot ever supply the hoped-for pair of closer positive infinite rails. This is a precise failed-route theorem, not a single-rail impossibility.

Related [full-bank signed gap fence](https://github.com/eliottcassidy2000/math/commit/2d0b407e03af1d3b7186397afb69b1ecddf9beb5), [9/8 ratio transfer](https://github.com/eliottcassidy2000/math/commit/42eecd2baf59f5f2b03fa7d8c7abe3ce61093272), [marked endpoint transfer](https://github.com/eliottcassidy2000/each-problem/commit/607511b86fe604bca2a65c7dcd8ea91f470dc81b), [spectral projection code S191](https://github.com/eliottcassidy2000/math/commit/2c2e4917d0f26d05404960fe766560bafb23385f). The energy argument applies to signed differences over Z, not binary finite-field automata and not the absolute differences in Gilbreath.

### Independent finite replay of the window classification, orders 2..18

```javascript

let out=[];for(let k=2;k<=18;k++){let n=1<<k,c=Array(k+1).fill(1);for(let i=1;i<=k;i++)c[i]=c[i-1]*(k-i+1)/i;c=c.map((x,i)=>x*((k-i)%2?-1:1));c[0]++;let rev=Array.from({length:n},()=>[]),deg=new Int32Array(n),edges=0;for(let x=0;x<n;x++){let sum=0;for(let i=0;i<k;i++)sum+=c[i]*((x>>i)&1);for(let z of [0,1])if(sum+z===0||sum+z===1){let y=(x>>1)|(z<<(k-1));rev[y].push(x);deg[x]++;edges++}}let q=[];for(let x=0;x<n;x++)if(deg[x]===0)q.push(x);for(let i=0;i<q.length;i++)for(let y of rev[q[i]])if(--deg[y]===0)q.push(y);let states=[];for(let x=0;x<n;x++)if(deg[x])states.push(x);let expected=[0,n-1];if(k%2)expected.push(1,n-2);expected.sort((a,b)=>a-b);if(JSON.stringify(expected)!==JSON.stringify(states))throw Error(k);out.push([k,n,edges,states])}console.log(out)

```
