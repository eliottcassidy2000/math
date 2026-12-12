# Sharp Hölder stability for several marked clique-degree readings

December 12, 2026. The [global marked-cut theorem](https://github.com/eliottcassidy2000/math/commit/ca7253029b208a94ecef4cb01dfa41b990807899) allows replacing any top s clique counts by s distinct proper degree readings. This is its quantitative counterpart. It borrows the archive's [vanishing-moment viewpoint](https://github.com/eliottcassidy2000/math/commit/2dff9741), but obtains a finite rigidity bound from sign variation, with no assertion about the Gaussian conjecture considered there.

Normalize order to 1. Let a,b be sorted nonnegative part lists of size k with the same chosen s clique-degree readings, and put q=k−s≥2. Write

```
epsilon = max over j=2,...,q of |sum(a_i^j)−sum(b_i^j)|.
```

Then the sorted matching error satisfies

```
sum_i |a_i−b_i| ≤ (4k+2) [ 4k (8k(q−1))^(q−2) epsilon ]^(1/q).
```

The exponent 1/q cannot be increased uniformly, even with every marked reading exact. The constant is not claimed optimal. For clique counts rather than power sums, Newton's polynomial formulas are Lipschitz on the normalized compact region, so the exponent is the same. If q=1 all proper marks and the total already specify each part.

## Quantitative separation

Define v(t)=sum_i(1[a_i≤t]−1[b_i≤t]) and F(t)=integral from 0 to t of v. By [the block sign-variation lemma](https://github.com/eliottcassidy2000/math/commit/ca7253029b208a94ecef4cb01dfa41b990807899), F has at most q−2 sign changes; that part of the proof only uses the exact marked readings and total, not exact lower moments. Also F(0)=F(1)=0, |F|≤1 by writing it as the difference of the two sums of (a_i−t)_+ or (b_i−t)_+, and F is k-Lipschitz.

Let M=max |F|, and let P(t)=± product(t−z_i) for actual sign changes z_i of F (choose a point in a zero gap when needed); take its sign so PF≥0. Its degree r is at most q−2. Its coefficient absolute sum is at most 2^r since every z_i lies in [0,1]. Twice integrating by parts, or integrating each hinge directly, gives

```
integral t^l F(t) dt = [sum(a_i^(l+2))−sum(b_i^(l+2))]/((l+1)(l+2)).
```

Consequently integral PF ≤2^r epsilon. For M>0, the interval within M/(2k) of a maximizer is contained in [0,1] and |F|≥M/2 there. Delete neighborhoods of radius d=M/[4k(q−1)] around the roots of P. They remove at most M/(2k) of interval length. On what remains |P|≥d^r≥d^(q−2), so integral PF ≥ M^q/[4k(4k(q−1))^(q−2)]. Comparing proves the bound for M. Finally the sorted matching error equals integral |v|: displacement intervals of opposite signs have disjoint interiors by sortedness. This is the total variation of F, at most (4k+2)M from its at most 2k breakpoints.

## Why the exponent is best possible

At any strictly increasing positive list, the q clique counts and s marked sums form coordinates locally. Indeed the q count gradients span evaluations of polynomials of degree ≤q−1; the s mark gradients are step vectors. A dependence would make such a polynomial constant on each of the s+1 rank blocks, so Rolle gives q−1 derivative zeros where only q−2 are possible, unless the polynomial is constant. The constant and the steps then vanish by reading blocks from the last one back. The inverse function theorem therefore gives distinct nearby a,b with equal marked sums and the first q−1 counts, but different q-th counts. Their power sums likewise agree through q−1 and differ at q.

Now replace each part x by (1−λ)/k + λx for 0<λ≤1. These lists retain identical marked sums and lower moments, the q-th discrepancy scales exactly as λ^q, and the matching distance scales as λ. A uniform exponent greater than 1/q is impossible. The test below checks the explicit [five-part example](https://github.com/eliottcassidy2000/math/commit/5276964eee8bc876ee80ca8a11ad4f5a1ebc6501) for q=4 at 21 rational scales, exactly. Its unnormalized fourth moment difference is 144.

```js
function verify(){
const a=[1n,4n,5n,6n,8n],b=[2n,2n,6n,7n,7n];
const sum=(x,j=1n)=>x.reduce((s,v)=>s+v**j,0n);
const delta=sum(a,4n)-sum(b,4n);
if(!delta)throw Error("fourth moment did not separate");
for(let j=0n;j<=20n;j++){
 const t=2n**j,D=120n*t;
 const move=p=>p.map(x=>24n*t+5n*x-24n);
 const A=move(a),B=move(b);
 if(sum(A)!==D||sum(B)!==D||sum(A.slice(0,3))!==sum(B.slice(0,3)))throw Error("marks changed");
 for(let l=1n;l<4n;l++)if(sum(A,l)!==sum(B,l))throw Error("lower moment changed");
 if(sum(A,4n)-sum(B,4n)!==5n**4n*delta)throw Error("wrong fourth-power scaling");
 if(A[0]-B[0]!==5n*(a[0]-b[0]))throw Error("wrong linear root scaling");
}
return delta.toString();
}
console.log(verify());
```
