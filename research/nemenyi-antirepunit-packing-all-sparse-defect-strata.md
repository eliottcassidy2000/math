# Packed alternating defect clusters maximize all sparse central strata in sufficiently large radix

In the central first-excess antipodal repunit transfer, the even and odd runner-up cases correspond to three/two actual defects. We now go beyond those particular strata: for d>=2 actual defects, b>=max(16,8d), r>=2d, and the central antiperiodic parity condition d≡r−1 mod2, the unique optimum *unordered gap multiset* in the fixed-defect stratum is

    {1 repeated d−1 times, r−2d+1}.

All d defects therefore form a contiguous path along the cyclic step-two graph. When r=2d they alternate perfectly. For r>2d there are 2r named central words attaining this fixed-stratum optimum; when r=2d there are four (two defect masks times two initial bits). This proves higher-gap optima for arbitrary d in an explicit large-radix region, independent of physical width. It does not rank noncentral competitors or assert the threshold on b optimal.

## Exact subset trace

Use the central transfer matrices A,D and rank-one defect A−D=u v^T from the [runner-up theorem](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb). Let C=binom(2b−1,b), K=C(b−1)/(b+1), L=2b−1, g_j=v^T A^j u, rho the Perron root, and h_j=g_j/rho^j. By expanding all marked defect locations, the exact trace divided by rho^r consists of

    tr(A^r)/rho^r + sum_(nonempty S⊆defects) (-1)^|S| rho^(-|S|) product_(gap j of S) h_j.

A gap here is the number of nonselected positions between consecutive selected defects; unselected defects revert to A in this expansion. This inclusion-exclusion preserves *all* genuine higher-order terms. In a fixed-d stratum the s=0 and s=1 terms are shared. The s=2 term has one pair factor h_i h_(r−2−i) per unordered defect pair, with i its actual intervening distance. We isolate this term and pay rigorously for everything else.

## Uniform constants

The [exchange proof](https://github.com/eliottcassidy2000/math/commit/f6914f8cf36fc49e1254c542cc16e68db221581e) and positive-root calculation give C<rho<C+1,
    h0=−2b,
    h1<=H=3/b,
    h_even increasing to a, h_odd decreasing to a,
    every h_j>0 for j>=1, a>=h2>=1/(b+1),
    u=h1−a>=h1−h3>=C²(6b−10)/(C+1)^3>3b/C.
The normalized roots are 0<t<s<b/C (negative root modulus<b) and h_n=a−B0 t^n−E0(−s)^n with B0,E0>0, B0+E0=a+2b<2b+1. Consequently for every j>=2
    |h_j−a|<=epsilon=(2b+1)b²/C² <=3b³/C².
All these bounds were already proved for b>=6 in the smaller exchange setting. We also use C>=b^6 for b>=16, by exact check at16 and the successive ratio 2(2b+1)/(b+1)>3>(1+1/b)^6. Thus no actual spectral approximations enter the proof.

For any fixed number d of defects and bound |h_j|<=H0 on gaps of all subsets, the absolute difference of the combined s>=3 terms between any two layouts is at most
    2 sum_(s>=3) binom(d,s)(H0/rho)^s <=4(d H0/rho)^3,
provided dH0/rho<=1/2. This follows by comparison with a geometric series. Both applications below satisfy the condition by b>=8d and C>=b^6.

## 1. Exclude physical adjacency

A packed step-two path exists for r>=2d, with no adjacent defects. Every pair factor in it is positive. In any word with physical adjacent defects, one pair has h0 h_(r−2)<=−2b/(b+1) and all other pairs have value at most H² (if another gap0 it is negative and only helps the bound). Here r>=5 in every nonempty parity-consistent case, so r−2>=3. With N2=binom(d,2), the packed-minus-adjacent pair gain, before dividing by rho², is at least
    2b/(b+1)−N2 H² >=32/17−9/128>1.
For the higher terms apply H0=2b since the only negative h is h0 and its magnitude exceeds H. The normalized higher-term absolute difference times rho² is <=32 b³ d³/rho <=32/512=1/16. Thus an adjacent layout cannot maximize. This separates actual adjacency before treating phase count.

## 2. Within nonadjacent layouts count exact step-two contacts

All pair gaps now >=1. If a pair is at cyclic distance two (at least one arc), exactly one gap equals1 (r>=5); its pair factor is h1(a+error), with |error|<=epsilon. It differs from a²+au by at most H epsilon. If neither gap equals1, its pair factor differs from a² by at most 2H epsilon, using positivity and |h|<=H.

Let e be the number of step-two unordered defect contacts. Then the pair sum is within 2N2 H epsilon of N2 a²+e a u. A change of at least one contact yields a pair gain >= a u−4N2 H epsilon. The uniform bounds imply
    a u>2/C,
    4N2 H epsilon <=18d²b²/C² <=(18/64)b^4/C² <1/C,
so the pair gain exceeds 1/C. For nonadjacent defect sets every higher subset also has gaps>=1, hence H0=H and its normalized higher-term discrepancy times rho² is <=4(dH)^3/rho <=108/(512 C)<1/C. Therefore increasing the number of step-two contacts always strictly increases the full exact trace, even when all higher marked interactions are retained.

## 3. Solve the graph contact maximum

On the r-cycle, the distance-two graph is one cycle if r odd, two cycles if r even. Because d<=r/2, for r>2d neither component is filled. Every induced path component with d_i selected vertices has at most d_i−1 edges. The maximum total is d−1, attained only by a single contiguous path of d selected vertices in the step-two graph. Such a choice has no physical adjacency and produces precisely d−1 gaps of length1, one remaining gap r−2d+1. If r=2d (even, d odd by parity), filling one step-two component gives d contacts, uniquely optimal. The marked cubic and all higher terms have already been controlled, completing the proof.

## 4. Exact independent checks

Using BigInt matrix products, every central defect mask at d=2..6, b=max(16,8d), and the admissible widths in [2d, min(18,2d+7)] agrees. Counts of optimal masks before the two initial sign choices are r for the path case and two for the closed cycle. The largest checked width was17, with 12,376 six-defect masks. No condition in the proof depends on this enumeration.

```js
for(let d=2;d<=6;d++){
 let b=Math.max(16,8*d),C=1n;for(let j=1;j<=b;j++)C=C*BigInt(2*b-j)/BigInt(j);
 let L=BigInt(2*b-1),K=C*BigInt(b-1)/BigInt(b+1),
 A=[[0n,C,1n],[1n,C,0n],[L,K,0n]],D=[[1n,C,0n],[0n,C,1n],[0n,K,L]],
 mul=(X,Y)=>X.map(row=>[0,1,2].map(j=>row.reduce((s,v,i)=>s+v*Y[i][j],0n)));
 for(let r=2*d+(d%2?0:1);r<=Math.min(18,2*d+7);r+=2){
  let max=null,opts=[];
  for(let mask=0;mask<1<<r;mask++){let n=0;for(let z=mask;z;z&=z-1)n++;if(n!==d)continue;
   let P=[[1n,0n,0n],[0n,1n,0n],[0n,0n,1n]],pos=[];
   for(let j=0;j<r;j++){let def=(mask>>j)&1;if(def)pos.push(j);P=mul(P,def?D:A);}
   let v=P[0][0]+P[1][1]+P[2][2];if(max===null||v>max){max=v;opts=[pos]}else if(v===max)opts.push(pos);
  }
  if(opts.length!==(r===2*d?2:r))throw Error("count");
  for(let P of opts){let g=P.map((x,i)=>(P[(i+1)%d]-x+r)%r-1).sort((x,y)=>x-y);
   if(!g.slice(0,d-1).every(x=>x===1)||g[d-1]!==r-2*d+1)throw Error("gap");}
 }
}
```

Three archive connections: [June lattice-gas overlap/Mayer defect invariant](https://github.com/eliottcassidy2000/math/commit/dc2888165ea4b5068def5bb2cb65f213b0b196e9), [higher interaction defect complex, arbitrary arity](https://github.com/eliottcassidy2000/math/commit/5e5349e0a81043bee8d634846b089ee6d0796d2a), [Paley cherry-cluster cancellation](https://github.com/eliottcassidy2000/math/commit/e15cbe8508758d6826c1a36b98c9d90f4ea69940). This transfers a pair-level invariant only after quantitatively pricing all actual higher-order terms, rather than assuming they vanish. The step-two contact graph is sufficient in this controlled sparse large-radix region and is not asserted sufficient for dense defects, a Collatz proof, or pi digits.
