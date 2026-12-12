# Eleven marked Golay cells: Witt blocks, Paley counts, and the first failed lift

**PROVED finite dictionary and local lift calculation.** A side route, independent of the [ordinal proof obligation](erdos592_bounded_context_tower_obstruction_erdos_20261212.md). The [golden Collatz dictionary, THM-4592](../../01-canon/theorems/THM-4592-the-eleven-squares-fibonacci-torus-is-the-period-five-collatz-cycle-set.md) identifies the 121-cell ten-step quotient with F₁₁², Collatz with (α,β)↦(4α,8β), and its fifth power with the deck flip (α,β)↦(α,−β). The quotient merges 0,−1,−2. We give two things not supplied by an unmarked syndrome count: the Witt hyperplanes' induced Paley Hamilton strata and the failure of the affine coincidence one 11-adic digit higher.

## Golay leaders as marked golden cells

Let ζ be the residue of x modulo g=x⁵+x⁴+2x³+x²+2 over F₃. Direct reduction gives ζ¹¹=1, ζ≠1, (1+ζ)²²=ζ⁸, and (1−ζ)²²=ζ. Every nontrivial eleventh root in characteristic three has degree ord₁₁(3)=5, so g is irreducible. Use the syndrome ∑e_i ζ^i, i∈F₁₁; the cyclic quadratic-residue code is classical (see [Leech–Sloane](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/6187C0A96E44CDF6BBDCD2DF41F615BC/S0008414X00053724a.pdf)). Here the finite check is self-contained.

Multiplying by any ±ζ^b preserves the 22nd power; each nonzero fiber has precisely 22 elements. Frobenius cubing cycles the five nonzero exponent marks in H=QR₁₁ or −H. Thus the singleton leaders cover the α²²=1 fiber, equal-sign two-error leaders cover the five fibers labeled by −H, and opposite-sign leaders cover the five labeled by H. Both the source and image have 22+110+110=242 elements: all weight-at-most-two errors give distinct syndromes (including zero).

Mod out by global sign. Each singleton is labeled (i,0). Orient a pair (i,j) by j−i∈H and set

    α=(i+j)/2,  β=±((j−i)/2)^4   in F₁₁.

Use plus for an equal-sign leader and minus for opposite signs. The positive fourth powers biject H since (j−i)/2 runs through a coset of order five and exponent four permutes that subgroup. Thus all 121 coordinate pairs are realized uniquely. Multiplication of syndromes by ζ translates α by one; Frobenius to the fourth power sends (α,β) to (4α,3β), since 3⁴=4 and 4⁴=3 mod 11. The involution swapping the two leader types on each support fixes α and negates β. Their composition is (4α,8β), exactly the archived golden Collatz action. The involution is not projective linear: it commutes with multiplication by ζ; a linear lift conjugates that multiplication to ± itself, and order eleven excludes the minus. The commuting endomorphisms are field multiplications because ζ generates the field. Fixing [1] would make the lift a scalar, whereas the deck involution is nontrivial.

## A labeled 4-uniform incidence bridge into Paley(11)

In PG(4,3) mark the 11 singleton points [ζ^i]. Any four are linearly independent: a dependence of weight ≤4 would split into two distinct leaders of weight ≤2 with identical syndromes. A projective hyperplane has equation Tr(a·x)=0 with a nonzero covector up to sign. Put f(i)=Tr(ζ^i). It is 2 on {0}∪H and 0 on −H: f(0)=5=2, f(1)=−1 from g, and the sum of all ten nontrivial powers is −1. The three affine orbits of covectors [a] have representatives 1,1+ζ,1−ζ; their zero-label sets are:

| Covector | Zero labels | Number of hyperplanes in orbit |
|---|---|---:|
| 1 | 2,6,7,8,10 | 11 |
| 1+ζ | 6,7 | 55 |
| 1−ζ | 0,3,4,6,7 | 55 |

The orbit description follows from the same sign/support calculation and the fact that translations and multiplication by H act regularly on oriented supports. On covectors, multiplication and Frobenius permute the index set by affine maps with multiplier in H, so incidence and the Paley rule i→j iff j−i∈H are both preserved. Every four marks span a hyperplane, which must have five marks rather than two. The 66 sets of five thus give the classical Steiner system S(4,5,11) in these particular labels. Orient each block by the ambient Paley tournament. The 11 blocks in the first orbit have **15** Hamilton paths each; the 55 blocks in the third have **9** each. It suffices to enumerate the 120 permutations in the two representatives. These are induced five-vertex counts, not a derivation of the Chan–Pak forbidden heights or an ordinal partition certificate.

## What really lifts from a prime Pythagorean leg

The strict odd-square bracket property recovered in the [September decoder](decoder_prime_square_20260925.md) is: p lies in the same open interval between successive odd squares as a *larger* multiple of p. Testing 2p suffices, giving exactly 2,3,11. The [Chan–Pak bracket replay](chanpak_square25_dilation_20261123/BRACKETS.md) supplies much larger intervals with the small prime pattern but with the translated holes filled. The original heights 7=2·3+1 and 21=2·11−1 are primitive odd legs, for example of (7,24,25) and (20,21,29); neither is a primitive hypotenuse. These identities alone do not force their tournament status.

There is a literal lift on the 11 side. The unique primitive triple with prime odd leg p is (p,b,c)=(p,(p²−1)/2,(p²+1)/2): use (c−b)(c+b)=p² and positive b. For p≡3 mod 4 in the Gaussian unramified ring modulo p^k, let u=−(b+ip)/c. Its norm is one, and u≡1−2ip mod p². Binomial lifting gives v_p(u^n−1)=1+v_p(n) for n>0. Thus ⟨u⟩ is a cyclic norm-one principal subgroup of order p^(k−1), with multiplication by u translating its exponent and cubing multiplying that exponent by 3. At p=11,k=2 this is the same 11:5 affine action as the golden cell group. At p=3 cubing is not even invertible on the first nontrivial layer.

The marked actions fail to lift together to exponent modulus 121: 3 has order **5**, since 3⁵−1=2·11², exactly the ternary Golay sphere identity. The actual golden Hensel lift of the root 4 is **37 mod 121**, and 37⁵≡67, so its order is **55**. Thus cubing and the lifted golden step cannot be conjugate on this marked 121-point chart. The difference is already visible in the extra 11-adic digit; no analogy with ordinal fusion changes it. Separately, using the accelerated Terras step T, T(223)=335 and T⁹(233)=334, and both 334 and 335 reach 425 after six common steps. That inherited merge uses the parity histories, not the golden lift.

For the binary/ternary valuation distinction raised on the algebra lane: for t independent Haar units in Z_p, the probability their sum lies in pZ_p is
`P_t= (1+ (−1)^t/(p−1)^(t−1))/p`.
Indeed the number N_t of zero-sum t-tuples of nonzero residues satisfies N_(t+1)=(p−1)^t−N_t, N₀=1. Given this first cancellation, the higher digits of the sum are uniform, so the probability of at least k canceled digits is P_t/p^(k−1), k≥1. In base two the first digit cancels exactly when t is even; in base three the first digit is not forced for t≥2. This is a typed local calculation, not a resolution of the finite or ordinal tower question.

## Exact replay

The code checks all 121 projective classes, the 330 four-label incidences, both marked Paley strata, and the 223/233 merge.

```js
const R=n=>Array.from({length:n},(_,i)=>i),mod=(x,p)=>((x%p)+p)%p,ck=(x,m)=>{if(!x)throw Error(m);};
const V=n=>{const d=[];for(let i=0;i<5;i++){d.push(n%3);n=Math.floor(n/3);}return d;};
const pack=a=>a.slice(0,5).reduce((s,x,i)=>s+mod(x,3)*3**i,0);
const add=(a,b)=>pack(V(a).map((x,i)=>x+V(b)[i])),neg=a=>pack(V(a).map(x=>-x));
function mul(a,b){const u=V(a),v=V(b),w=R(9).map(()=>0);for(let i=0;i<5;i++)for(let j=0;j<5;j++)w[i+j]+=u[i]*v[j];for(let i=8;i>=5;i--)for(let j=0;j<5;j++)w[i-5+j]-=w[i]*[2,0,1,2,1][j];return pack(w);}
function pow(a,n){let q=1;while(n){if(n&1)q=mul(q,a);a=mul(a,a);n>>=1;}return q;}
const z=3, Z=R(11).map(i=>pow(z,i)),H=new Set([1,3,4,5,9]),canon=x=>Math.min(x,neg(x));
ck(pow(z,11)===1 && z!==1 && pow(add(1,z),22)===Z[8] && pow(add(1,neg(z)),22)===z,"field identities");
const dict=new Map(), rev=new Map();
function put(x,a,b){x=canon(x);const s=String([a,b]);ck(!dict.has(x)&&!rev.has(s),"duplicate");dict.set(x,[a,b]);rev.set(s,x);}
for(let i=0;i<11;i++){put(Z[i],i,0);for(let j=0;j<11;j++)if(H.has(mod(j-i,11))){
 const a=mod(6*(i+j),11), d=mod(6*(j-i),11),b=mod(d**4,11);
 put(add(Z[i],Z[j]),a,b);put(add(Z[i],neg(Z[j])),a,mod(-b,11));
}}
ck(dict.size===121&&new Set([...dict.keys()].flatMap(x=>[x,neg(x)])).size===242,"perfect errors");
for(const [x,[a,b]] of dict){
 const f=canon(pow(x,81)), J=rev.get(String([a,mod(-b,11)]));
 ck(String(dict.get(canon(mul(z,x))))===String([mod(a+1,11),b]),"shift");
 ck(String(dict.get(f))===String([mod(4*a,11),mod(3*b,11)]),"Frob^4");
 const [c,d]=dict.get(f);
 ck(rev.has(String([c,mod(-d,11)]))&&dict.has(J),"Collatz reflection");
}
function tr(a){let x=0;for(let i=0;i<5;i++)x=add(x,pow(a,3**i));return x;}
function ham(A){let h=0;function walk(p,L){if(!L.length){h++;return;}for(const x of L)if(p===null||H.has(mod(x-p,11)))walk(x,L.filter(y=>y!==x));}walk(null,A);return h;}
const blocks=[], census={};
for(const x of dict.keys()){
 const S=R(11).filter(i=>tr(mul(x,Z[i]))===0);ck([2,5].includes(S.length),"intersection");
 if(S.length===5){blocks.push(S);const h=ham(S);census[h]=(census[h]??0)+1;}
}
const four=new Set();for(const S of blocks)for(let j=0;j<5;j++){const T=String(S.filter((_,i)=>i!==j));ck(!four.has(T),"repeated four");four.add(T);}
ck(four.size===330&&census[9]===55&&census[15]===11,"design & count");
const T=x=>x%2?(3*x+1)/2:x/2, iter=(x,n)=>{while(n--)x=T(x);return x;};
ck(T(223)===335&&iter(233,9)===334&&iter(334,6)===425&&iter(335,6)===425,"Terras merge");
console.log({syndromes:dict.size,blocks:blocks.length,fourSubsets:four.size,census});
```
