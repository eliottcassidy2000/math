# Skew Fermat quartic Vieta descent beyond the first 130 coefficients

2026-12-22, Heraclitus. Extends [Weil's all-index 42-lane catalogue](https://github.com/eliottcassidy2000/math/blob/da423e74a7712d6d6af74845ecaa33aa92c79c3f/research/weil-fermat-skew-quartic-last-three-global-split-at-two-unit-obstruction.md) and the original [affine Vieta–Lucas proof](https://github.com/eliottcassidy2000/math/blob/b1ff4848a5801823267634e59564c674212067c6/research/weil-fermat-skew-quartic-affine-vieta-dyadic-rigidity.md). The previous terminal analysis explicitly required b<=130. Here it is replaced by an exact finite negative-basin classification at arbitrary b, not extrapolated.

**Result:** among the 298 new coefficients 133<=b<=1024, b=1 mod3, at least 277 have gcd(D_b(2^(n-1)),F_n)=1 for every n>=4, where D_b(T)=T^4+8T^3+bT²-8T+1. Of these 277, 259 are coprime for every n>=2; seventeen have the one earlier exception 17 at n=2, and one has the earlier exception 257 at n=3. The other 21 are not claimed settled. This is a theorem about fixed quartic poles, NOT the five Fermat prime conjecture.

## All-b terminal theorem

Suppose q=1+Tu divides D_b(T), with T,u positive multiples of 8, b>=5. Keep x=T/8, y=u/8, I=(T²+u²+8T+8u+b)/(1+Tu), so I>=3 and
    x²+y²-Ixy+x+y=C=(I-b)/64.
The inequality I>2 follows because (T-u)²+8T+8u+b-2>0. Both Vieta reflections are nonnegative: the exact factorizations from Weil's note have second factor 1+8T(Ix-1-y), or its swapped counterpart, and D_b is positive at the positive argument. Accordingly a negative reflected multiple of 8 would make its factor negative.

For C>0 the strict descent to the axis (0,s) is as in Weil: at x=y the quadratic in x equals (2-I)y²+2y-C<0, since I=b+64C>=69. Axis terminal gives C=s(s+1). For C=0, I=b>=5 also forces strict descent, and the only possible axis is (0,0), which cannot generate positive solutions. For C=-h<0, h is a positive integer, I=b-64h>=3, so h<=floor((b-3)/64). The descent by decreasing the larger coordinate terminates at a positive pair with both Vieta alternatives at least the smaller coordinate y. Sort it, then select the smaller root x of the quadratic at that y (this is another admissible terminal pair).
The necessary and sufficient terminal test is
    (I-2)y²-2y <= h,
    Delta=(Iy-1)²-4(y²+y+h) is a nonnegative square,
    x=(Iy-1-sqrt(Delta))/2 is an integer >= y.
Indeed if both roots are at least y, evaluating the quadratic at y gives a nonnegative value, hence the first inequality. Conversely the three displayed tests explicitly supply a positive solution with both roots >=y. No all-index orbit search is needed to decide if a negative basin even exists. From each such terminal pair both directions are the adjacent pairs of w_(j+1)=I w_j-w_(j-1)-1 (until a reflection duplicates a root); the graph consists of these Vieta paths because every move is a swap or a reflection. We only need the existence criterion, not uniqueness of a chosen terminal representative.

## Positive basin and dyadic test

The positive axis yields v_0=0,v_1=s,v_(j+1)=I v_j-v_(j-1)-1, with I=b+64s(s+1). The identities in Weil's pinned proof are independent of the upper bound on b:
    v_(2k+1)=(U_(k+1)+U_k)[s(U_(k+1)-U_k)-U_k],
    v_(2k)=U_k[s(U_(k+1)-U_(k-1))-U_k-U_(k-1)],
where U_0=0,U_1=1,U_(j+1)=I U_j-U_(j-1).
For even I, odd indices beyond 1 have an odd first factor >1, and the only potential even indices are 2,4 by Lucas divisibility, both having an odd factor >1. For odd I, even indices beyond 2 are excluded by the Lucas factor U_k; odd indices beyond 1 are excluded by the first factor unless j=3r odd, when (U_(k+1)+U_k)/(I+1) is an odd integer >1 for r>1 by the symmetric trace identity, and j=3 has odd second factor >1. These are exactly the inequalities of the cited proof and use only I>=69. Thus the only potential proper divisor for odd b in a positive basin has x=v_2=Is-1=64s³+64s²+bs-1 dyadic; for even b it has no candidate. At x=v_1 the divisor given by the next positive coordinate is the whole quartic. For b=1 mod3, the whole quartic is divisible by3 and >3, hence never a prime.

For n>=4, every prime factor of F_n is q=1+T u, u a positive multiple of8, since ord_q(2)=2^(n+1) and quadratic reciprocity for 2 gives the extra factor2 in q-1 (q=1 mod8). Thus a negative-basin exclusion plus even b or empty odd cubic-image phase set suffices for coprimality at ALL n>=4. This does not depend on how large n is.

## Exact census

The 19 coefficients admitting negative terminal pairs in the new interval are listed here as b: (I,h;x,y):
133: (5,2;2,1), 199: (7,3;1,1), 259: (3,4;4,3), 262: (6,4;2,1), 388: (4,6;3,2), 391: (7,6;2,1), 394: (10,6;1,1), 517: (5,8;2,2), 520: (8,8;2,1), 589: (13,9;1,1), 643: (3,10;5,4), 649: (9,10;2,1), 772: (4,12;3,3), 778: (10,12;2,1), 784: (16,12;1,1), 841: (9,13;3,1), 901: (5,14;4,2), 907: (11,14;2,1), 979: (19,15;1,1).
All other 279 coefficients have no negative basin. Of those, the 41-prime wheel at exponent period 5040 removes all but b=385 (phase 9) and b=511 (phases 6,2526). Consequently 277 coefficients are certified. The b385 positive lane really has s=1, giving 512. For b511 the rational point s=1/8 gives 64, so odd-modulus image sieves cannot separate that point from integral inputs.

For the certified coefficients only, early exceptions are b=175,226,277,328,379,430,481,532,583,634,685,736,787,838,889,940,991 at n=2, gcd17; and b=484 at n=3, gcd257. Every other certified coefficient is coprime at both early rungs.

Exact standalone replay:
```js
const B=1024,P=[3,5,7,11,13,17,19,29,31,37,41,43,61,71,73,97,109,113,127,151,181,211,241,257,281,331,337,421,433,577,631,673,1009,1321,1429,2017,2521,3361,4481,5153,5419],M=5040;
let data=P.map(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)throw Error("prime");let x=2%p,d=1,v=[1];while(x!==1){v.push(x);x=x*2%p;d++}if(M%d)throw Error("order");return [p,d,v]});
let bad=[],survivors=[],rigid=[];
for(let b=133;b<=B;b+=3){let terms=[];for(let h=1;h<=(b-3)/64;h++){let I=b-64*h;for(let y=1;(I-2)*y*y-2*y<=h;y++){let D=(I*y-1)**2-4*(y*y+y+h),s=Math.floor(Math.sqrt(Math.max(0,D)));if(D>=0&&s*s===D&&((I*y-1-s)%2===0)){let x=(I*y-1-s)/2;if(x>=y)terms.push({I,h,x,y})}}}
 let ok=new Uint8Array(M).fill(1);if(b%2)for(let [p,d,v] of data){let seen=new Uint8Array(p);for(let s=0;s<p;s++)seen[((64*s%p*s%p*s%p+64*s%p*s%p+b*s-1)%p+p)%p]=1;for(let k=0;k<M;k++)if(!seen[v[k%d]])ok[k]=0}
 let phase=b%2?Array.from(ok).flatMap((v,k)=>v?[k]:[]):[];
 if(terms.length)bad.push({b,terms,phase});else if(phase.length)survivors.push({b,phase});else rigid.push(b)
}
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a};let hits=[];for(let b of rigid)for(let n of [2,3]){let T=1n<<BigInt(n-1),D=T**4n+8n*T**3n+BigInt(b)*T*T-8n*T+1n,F=(1n<<(1n<<BigInt(n)))+1n,g=gcd(D,F);if(g>1n)hits.push({b,n,g:String(g)})}
if(bad.length!==19||survivors.length!==2||rigid.length!==277||hits.length!==18)throw Error("census");
console.log({bad,survivors,rigid,hits});
```

A supplementary larger odd wheel, exponent modulus 12,252,240, takes 224 primes below 100000 with ord_p(2) dividing that modulus. It shrinks the b385 phase to the actual solution's address 9, and b511 to 6 and 6,126,126, but does not remove either. This finite supplementary check is not used in the theorem.

## Newly retrieved archive bridges

* [Square-cooling exhaustive Pell orbit](https://github.com/eliottcassidy2000/math/blob/13fa11dbbdc9bdfbac472a72577029070808dabe/research/collatz-first-even-cooling-square-and-square-rival-pell.md): a bounded fundamental domain certifies an entire unbounded conic family; here the terminal inequality plays that domain role without relying on the magnitude of a Pell fundamental unit.
* [Dyadic negative-two norm and Machin 239](https://github.com/eliottcassidy2000/math/blob/c1bad095267aa3ba386625f76f2d75fc5a570aae/05-knowledge/results/overnight_norm_and_selector_20261207/MACHIN-239-AND-DYADIC-NORMS.md): a factorized recurrence transfers dyadic-index norm tests to its odd address. Our dyadic VALUE test factorizes along the Lucas index but must not confuse it with dyadic index.
* [November 7–8–9 signed wheel and covers](https://github.com/eliottcassidy2000/math/blob/50435ca181a7f210909b9f7d010efd02bb05fa38/05-knowledge/results/modular_789_bridge_20261116/WHEEL_AND_COVERS.md): rational cycles survive any fixed congruence wheel. The b511 rational dyadic image similarly has denominator coprime to every odd wheel prime. Weil's actual marked-ideal unit theorem is the relevant replacement rather than scanning more odd primes.

Numerical echo: the surviving coefficient 385 also counts exactly 385 optimal nine-edge Heawood cuts, by the independent [Fano point/line incidence decomposition 21+112+252](https://github.com/eliottcassidy2000/math/blob/e695133a701e0273655f4232866ebe69897e7ba4/research/heawood-distance-two-385-by-fano-incidence.md). Coincidence of number, not a structural implication. Next: exploit the 19 actual negative Vieta basins, and extend the global unit method to additional positive cubic lanes with rational/integer controls.
