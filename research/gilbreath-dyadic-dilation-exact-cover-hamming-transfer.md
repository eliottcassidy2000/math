# Dyadic dilation transfers exact Hamming work into gate-cover work

Use the zero-padded path-cover model for [cap-three switch clusters](https://github.com/eliottcassidy2000/math/blob/d79a6b34537653971654acbbe2e10678a662dd76/research/gilbreath-nearby-switch-exact-cancellation-and-carry-budget.md). Let D=1+X over F₂. Write F_a(H) for total minimum vertex cover in the first H rows of the switch tape a, and W_a(H) for the sum of their Hamming weights. Then for *every* finite cluster a, every integer H≥0, and d=2^q≥2,
```
F_(a(X^d))(dH) = (2·3^(q−1)) W_a(H).
```
The case d=2 is the same-parity pairing identity in the linked paper. The general factor explains the exact normalization: the asymptotic normalized cover coefficient of a(X^d), in units of the one-pulse cover, equals the normalized Hamming work of a, independently of q≥1.

**Proof.** At row dj+r, 0≤r<d, the switch polynomial is D^r·(D^j a)(X^d). Each occupied ancestral site puts the Lucas mask of r in its own block of length d. If r<d−1, the occupied part ends at or before offset d−2, giving a separating zero between blocks. If r=d−1, the mask fills the block, but its run length d is even. Fusing neighboring full blocks preserves the sum of their covers because ceiling(dh/2)=hd/2. Thus each ancestral site costs independently C(D^r), for every r. The sum over r<d is the one-pulse horizon value 2·3^(q−1), by pairing even and odd rows by the low binary digit. This proves the identity without classifying interactions in a general mixed-parity cluster.

**Spectrum transfer and distinction.** By the [exact low Hamming spectrum](https://github.com/eliottcassidy2000/math/blob/1bae42445e2d444a6aa2412a9c7c9a88d5127170/research/gilbreath-hamming-spectrum-first-accumulation-and-next-gap.md), the static-cover coefficient spectrum on clusters supported in one parity class has precisely that same sequence accumulating at 3/2, then the first value 43/27; 3/2 is not attained on that class. On mixed rails 3/2 *is* attained, already by the cluster 1+X+X³. For a direct calculation use the all-scale block law with T=4: F(8)=29 and F(16)=83 (the replay below verifies them), hence the coefficient is 3/2. Thus reordering by parity and then discarding the parity label changes the spectrum itself. None of these finite-cluster identities certifies the unbounded prime height premise.

~~~js
function D(a){return a.slice(1).map((x,i)=>x^a[i]);}
function C(a){let z=0;for(let j=0;j<a.length;){if(!a[j]){j++;continue;}let k=j+1;while(k<a.length&&a[k])k++;z+=Math.ceil((k-j)/2);j=k;}return z;}
function cost(a,T){let z=0;for(let t=0;t<T;t++){z+=C(a);a=D(a);}return z;}
let tests=0;for(let q=1;q<=4;q++)for(let n=1;n<128;n++)for(let h=1;h<=8;h++){let d=2**q;
let x=[...Array(8).fill(0),...Array.from({length:7},(_,i)=>(n>>i)&1),...Array(8).fill(0)];
let y=x.flatMap(v=>[v,...Array(d-1).fill(0)]),F=0;
for(let j=0;j<h;j++){F+=x.reduce((a,b)=>a+b,0);x=D(x)}
if(cost(y,d*h)!==2*3**(q-1)*F)throw Error([n,q,h]);tests++}console.log({tests});
const x=[...Array(16).fill(0),1,1,0,1,...Array(16).fill(0)];
if(cost(x,8)!==29||cost(x,16)!==83)throw Error([cost(x,8),cost(x,16)]);
~~~
