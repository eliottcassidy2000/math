# A sixth root of the pentagon needs thirteen labels; rotation eventually fails

On five labels a pentagon reversal mask yields an irreducible quadratic on the four-dimensional symplectic space. Keep that operator as the target and allow repeated symplectic pairs. The smallest lift that has a sixth root uses **13 physical labels**. On those labels the two Paley masks have explicit circulant roots, each using four unoriented steps. But on **157 labels** the Paley mask has sixth roots and *none can preserve a nontrivial translation*. This separates extension cost in the whole tournament dictionary from cost in the translation-invariant chart.

## The extension bound, including physical roots

On odd N=4s+1 use the [anchor-independent even-weight space and dot form](https://github.com/eliottcassidy2000/math/commit/c50bdc4280e191516b3ee589cc3feb633c345923). Suppose the target A kills the constant vector and is invertible on W, with A²+A+I=0 there. Then W is a symplectic space of even dimension 2s over K=F₄ (so N=4s+1 is necessary, not an extra restriction on candidates), using A as multiplication by one primitive cube root λ. The binary form is the trace of a unique balanced K-form; it is alternating because both the original form and its product with A are alternating. Any physical graph root R must commute with A and preserve its kernel. Since R has zero diagonal, 1·R1=0, so on this odd number of labels R1=0. Thus *every* physical root here is even-degree and comes from the symplectic dictionary, not just ones assumed even-degree in advance.

For exponent 2^k 3^e put D=3^e. A scalar preimage of λ must have odd order exactly 3^(e+1), and conversely the scalar equation has D such preimages. They form one orbit of degree D over F₄, since v₃(4^d−1)=1+v₃(d). If R has nilpotent parts, its underlying field part still lies in F_(4^D). All equal-length primary chains must occur in pairs: the self-moments vanish because the form and its product with R are alternating. Consequently **D divides s**. Conversely if D divides s, give W the structure of a 2s/D-dimensional symplectic space over F_(4^D), transfer its form by the field trace to K, and let R multiply by a scalar preimage. Symplectic bases identify the transferred form with the given one. This also gives an explicit algorithm for a labeled adjacency, with no guess at graph sparsity. We use the [marked extension cost](https://github.com/eliottcassidy2000/math/commit/bb11d5f01a1b827797d4c1c047e99ef5bfe04e3e) here, with the rotation restriction tested separately below.

For a sixth root, s must be a multiple of three, so the first carrier has N=13. At this minimum all roots are semisimple: a lone chain of length two cannot be paired, while two length-one chains fit. The centralizer of a root inside the symplectic group over K is Sp₂(64), the isometry group of the field-valued form. The trace construction shows all roots lie in one Sp₆(4) orbit, since the three possible scalar choices are conjugate over K. Therefore for either fixed Paley target at 13 there are precisely

    |Sp₆(4)| / |Sp₂(64)| = 15,667,200

labeled graph roots. This is a count on a *prescribed graph*, not an average over similar targets and not an A000568 orbit count.

## The 13-step chart and the two triples

Write an unoriented step j for the operator z^j+z^(13−j), with z the physical translation. All calculations use F₂[z]/(z^13−1); the identity on W is I+J (zero on the constant vector). The number 2 has order 12 mod 13, so the even-degree undirected circulants identify with F₆₄. The residue steps {1,3,4} and nonresidue steps {2,5,6} give the two nontrivial elements of its F₄. In this literal chart,

    R = steps {1,2,4,5}
    R³ = steps {1,3,4}
    R⁶ = steps {2,5,6}.

Squaring R gives a root of the other target. The six order-nine field elements form one binary Frobenius orbit, so all six possible circulant roots across the two targets have four step pairs (degree eight); each target has exactly three of these roots. This sparsity claim is only for circulant roots.

The old triples have an exact relation after folding steps mod 13, beyond their different triangle holonomies. The triples (2,−5,3) and (−1,5,−7) become {2,3,5} and {1,5,6}. Multiplication of all steps by 4 carries the first folded support to the second. Thus **the second operator is the fourth power of the first**, and both have multiplicative order 63. They are not sixth roots of the Paley operators. Folding forgot signs and order; it does not identify the original signed triples as integral objects.

This gives three distinct levels of the small geometry. A pentagon has five F₄ lines, each with three nonzero binary points. The 13-label root has 65 F₆₄ lines, each containing 21 F₄ lines, and a nonzero vector on a line marks an F₄ frame (v,Rv,R²v). On the five-label pentagon the shorter marked frame is (v,Av) over F₂. These are finite cyclic-frame facts, not descent or a comparison of crystalline lines across primes.

## Why 157 is the first translation gap among the Paley primes

For any prime L≡5 mod 8 the Paley adjacency and its complement satisfy A²=A+I+J over F₂. This can be checked by counting common neighbors: the two ordinary intersection numbers are (L−5)/4 and (L−1)/4, so their reductions are zero on edges and one off edges. Alternatively those counts follow by expanding the quadratic indicator and using Σ_x χ(x(x−1))=−1: the latter identity follows by factoring the associated conic into two variables with product one. Thus the symplectic criterion applies with s=(L−1)/4. For these primes the order r of 2 mod L has v₂(r)=2, since 2 is a quadratic nonresidue. In each Frobenius component, inversion is z↦z^(2^(r/2)), so the undirected circulant ring on W is a product of (L−1)/r fields of order 2^(r/2). In each the Paley value has order three. Therefore the same power equation has a **circulant** root iff D divides r/4. Any nontrivial translation of the prime carrier generates the full rotation, so there is no intermediate translation symmetry to retain. For e=1 the first admissible primes and orders are

| L | 13 | 37 | 61 | 109 | 157 |
|---:|---:|---:|---:|---:|---:|
| ord_L(2) | 12 | 36 | 60 | 36 | 52 |

At 157 the whole symplectic space can mix the field components (s=39), but each of the three rotation components is F_(2^26), which has no ninth roots of unity. This is an exact obstruction to the rotation chart, not to the root.

## Three archive checks

- [Prime 157 in the four-menu Gilbreath interaction](https://github.com/eliottcassidy2000/math/commit/f330edd65f09848e176e7d1e637a4c2e99a985fd) suggested checking the first place a factorwise architecture loses the global solution. The shared number 157 is a coincidence here, not a common singular-series formula.
- [The lonely-runner 13-ratio peel](https://github.com/eliottcassidy2000/math/commit/8ad034df1d57e0e985064f9f6518c8b0cd2ab8dc) is a useful control: its 13 is an optimal condition in a particular geometric argument, not a runner interpretation of the field-degree lower bound.
- [The polarity determinant pentagon](https://github.com/eliottcassidy2000/math/commit/7f63d8f4142d2b50f6d693bd200ac423940d379a) isolates another literal F₄ threshold. Here the extra ingredient is the extension to F₆₄ for order nine, not the packing density.

## Replay (Node.js)

```js
const pop=x=>x?1+pop(x&(x-1)):0;
function ring(n){
 const full=(1n<<BigInt(n))-1n,J=full,E=J^1n;
 const mul=(x,y)=>{let z=0n;for(let i=0;i<n;i++){if(y&1n)z^=x;y>>=1n;x=((x<<1n)&full)|(x>>BigInt(n-1));}return z;};
 const pow=(a,k)=>{let y=E;for(let x=a;k;k>>=1){if(k&1)y=mul(y,x);x=mul(x,x);}return y;};
 const board=(m)=>{let z=0n;for(let j=1;j<=n/2;j++)if(m>>(j-1)&1)z^=(1n<<BigInt(j))+(1n<<BigInt(n-j));return z;};
 const steps=(z)=>Array.from({length:n>>1},(_,i)=>i+1).filter(i=>z>>BigInt(i)&1n);
 return {pow,board,steps,mul,E,J};
}
const T=ring(13), A=s=>T.board(s.reduce((v,j)=>v^(1<<(j-1)),0));
const L=A([1,3,4]), L2=A([2,5,6]);
if(T.pow(L,2)!==L2||T.pow(L,3)!==T.E)throw Error("Paley");
const a=A([1,2,4,5]);
if(T.pow(a,3)!==L||T.pow(a,6)!==L2)throw Error("root");
const lx=A([2,3,5]),rx=A([1,5,6]);
if(T.pow(lx,4)!==rx||T.pow(lx,9)===T.E||T.pow(lx,21)===T.E||T.pow(lx,63)!==T.E)throw Error("triples");
const hist={};
for(let m=1;m<64;m++){
 const x=T.board(m), k=[1,3,7,9,21,63].find(k=>T.pow(x,k)===T.E);
 if(k===undefined)throw Error("not a field");
 (hist[pop(m)]??={})[k]=(hist[pop(m)][k]||0)+1;
}
const primes=[];for(let p=2;p<=157;p++)if(primes.every(q=>p%q))primes.push(p);
function ord(p){let x=2,n=1;while(x!==1){x=x*2%p;n++;}return n;}
const test=primes.filter(p=>p%8===5&&(p-1)%12===0).map(p=>[p,ord(p)]);
if(JSON.stringify(test)!=="[[13,12],[37,36],[61,60],[109,36],[157,52]]")throw Error("first gap");
function sp(j,q){let x=q**BigInt(j*j);for(let i=1;i<=j;i++)x*=q**BigInt(2*i)-1n;return x;}
console.log({hist,test,roots:String(sp(3,4n)/sp(1,64n))});
```
