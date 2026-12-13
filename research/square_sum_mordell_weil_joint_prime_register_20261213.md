# Two individually attainable square-contact marks with no joint rational lift

The atlas already has [Hardy’s one-prime obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/41a8790d19281bf19396099b95d2a4a3fb317076/abstract-concepts/three-contact-mordell-weil-reduction-obstruction-mod37.md) for parents (1,6,11), and [the common-guard construction](https://github.com/eliottcassidy2000/abstract-structures/blob/fb65a11168f89c8945db82eebc8881ca43697ef8/concepts/square-sum-endpoints/simultaneous-local-hub-guards.md) which works precisely because its local marks originate at the same rational point. Here the two separate marks are each rationally attainable, but their combination fails. The full unsigned two-prime label register stabilizes after the first digit.

**Exact result.** Let x be a positive rational label with x+1, x+6 and x+11 rational squares. Among labels integral at both primes, the admissible initial digits are precisely
`x ≡ 27 mod 37,    x ≡ 3,6,26 or 31 mod 47.`
Every combination of later digits extending those residues is attainable to arbitrary prescribed finite precision, together with any real open positive interval and with finitely many unwanted extra contacts forbidden. In contrast, the separate mod-47 image also includes 1 and 36. For example, x≡27 mod37 and x≡1 mod47 are separately attained by actual positive rational solutions, but no common one exists. The claim concerns unsigned labels; prescribing independent signs for the three root coordinates is another register.

## The finite synchronization

Shift X=x+6. The saturated group for E:Y²=X³−25X has rank one with generator G=(−4,6) and full rational two-torsion, as in the cited atlas source. The halving criterion gives labels exactly as affine X-coordinates of 2E(Q), so put R=2G. Its reductions have orders 3 and 12 at 37 and 47 respectively. Therefore both reductions must use the **same index** j, with mod-37 index equal to mod-47 index modulo three. From j=0,…,11 the mod-47 labels are
`pole,6,31,1,26,3,36,3,26,1,31,6.`
At 37 the label reduces to the pole iff 3 divides j, and otherwise has residue 27. This proves the restriction, with the nonattainability visible in the numbers alone. Separately, j=1 has a positive label at 37, while j=3 has a positive label at 47 (the X-coordinate of 6G is greater than 6). This is not merely local solvability at the second prime.

## All higher digits are independent once the common index is fixed

The exact formal parameter t=−X/Y on 12R=24G satisfies t/37≡4 mod 37 and t/47≡36 mod 47. Thus this step generates a dense subgroup in the product of both depth-one formal kernels. Indeed the elliptic formal logarithm at these odd good primes takes the depth-one kernel isomorphically to pZ_p and preserves the first digit; the multiples of one pair of unit-scaled generators are jointly dense by ordinary CRT. All jR+n(12R) therefore realize all formal digits on their joint residue balls. On every surviving residue ball both reductions have Y≠0, so X is a local integral coordinate by the implicit function theorem; all later label digits follow. For any requested finite precision, the corresponding n conditions are a union of integer congruence classes. Within a nonempty class the real non-torsion step stays on the identity circle and is dense there. Remove finitely many bad points for unwanted fourth contacts by the [genus-two guard](square_sum_three_port_guard_and_bipartite_compiler_20261213.md). The rational solution can be confined to any positive open interval.

## Finite arithmetic replay

```js
const G=[-4,6];
const out=[];
for(const p of [37,47]){
  const m=x=>(x%p+p)%p, inv=x=>{for(let i=1;i<p;i++)if(m(i*x)===1)return i;throw Error("inverse");};
  const add=(P,Q)=>{if(!P)return Q;if(!Q)return P;const [x,y]=P,[z,w]=Q;
    if(x===z&&m(y+w)===0)return null;
    let s=x===z?m((3*x*x-25)*inv(2*y)):m((w-y)*inv(z-x));
    const X=m(s*s-x-z);return [X,m(s*(x-X)-y)];};
  const g=G.map(m), r=add(g,g), a=[null];
  for(let k=1;k<12;k++)a[k]=add(a[k-1],r);
  const order=a.findIndex((v,i)=>i>0&&!v);
  if(p===37?(order!==3||a[1][0]!==33):(order!==-1||add(a[11],r)!==null))throw Error("order");
  out.push(a.map(v=>v?m(v[0]-6):null));
}
if(JSON.stringify(out[1])!=="[null,6,31,1,26,3,36,3,26,1,31,6]")throw Error("labels");
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);return b<0n?[-a/g,-b/g]:[a/g,b/g];};
const A=([a,b],[c,d])=>Q(a*d+b*c,b*d), M=([a,b],[c,d])=>Q(a*c,b*d);
const neg=([a,b])=>[-a,b], S=(a,b)=>A(a,neg(b)), D=([a,b],[c,d])=>Q(a*d,b*c);
const sum=(P,T)=>{const [x,y]=P,[z,w]=T;
 const l=x[0]*z[1]===z[0]*x[1]?D(S(M(Q(3),M(x,x)),Q(25)),M(Q(2),y)):D(S(w,y),S(z,x));
 const X=S(S(M(l,l),x),z);return [X,S(M(l,S(x,X)),y)];};
const P=G.map(x=>Q(x)), P2=sum(P,P); let T=sum(P,P2);
if(T.map(x=>x.join("/")).join()!=="-2439844/5094049,39601568754/11497268593")throw Error("3G");
for(let i=0;i<3;i++)T=sum(T,T);
const [a,b]=D(neg(T[0]),T[1]);
for(const [p,u] of [[37n,4n],[47n,36n]])if(b%p===0n||a%p!==0n||(a/p-u*b)%p!==0n)throw Error("formal step");
```

## Method comparisons, not extra claims

- The [metallic continued-fraction census](https://github.com/eliottcassidy2000/math/blob/1a54c5b8d7c83f510cba8d895c39bc7d4bfd905e/04-computation/jc2_golden_corner_census_and_metallic_stratification.py) distinguishes a finite Euclid proxy from the full Jacobian question. Here the finite index register is sufficient only because the formal-step calculation exhausts the omitted digits.
- The [Gray-code/deletion archive](https://github.com/eliottcassidy2000/math/blob/1a54c5b8d7c83f510cba8d895c39bc7d4bfd905e/05-knowledge/results/gray_code_s160.out) keeps a corrected numerical trace and rejects locality of a scalar path-count difference. In the present example one-coordinate counts likewise fail; the shared j is the transport variable.
- The [proper toric determinant budget](https://github.com/eliottcassidy2000/math/blob/1a54c5b8d7c83f510cba8d895c39bc7d4bfd905e/05-knowledge/results/absolute_toric_face_frobenius_global_determinant_budget_20261210.md) keeps a gluing defect that fiber specialization loses. Here taking the product of separate images also loses a defect: the finite shared index survives as a restriction even after each formal kernel is fully available.
