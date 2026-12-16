# Every finite wheel admits a periodically persistent orange tape

The [explicit 105 and 1155 examples](https://github.com/eliottcassidy2000/math/blob/b59aa7daa9491d972150bb42d6fc1adc9d72eada/research/gilbreath-larger-wheel-persistent-orange-parity-cycles.md) have low caps. Here is a general construction rather than a search for low caps. It demonstrates a limitation of **every fixed finite odd-prime wheel** for proving uniform cooling. It is not a counterexample for consecutive primes, and it does not assert that an orange cell stays at the left wall.

Let W be odd and divisible by 15, and let $J(W)$ denote the largest cyclic difference between consecutive units modulo W (this is the usual Jacobsthal gap in difference convention). Then there is a positive periodic half-gap tape, admissible with a **single prime-residue phase across the entire tape** at every prime of W, with cap $2J(W)$ and a period of length $\varphi(W)-1$, such that every positive-depth Gilbreath row has an entry at least two. For an arbitrary finite odd-prime wheel, adjoin 3 and 5 to apply this result: admissibility for the larger wheel implies admissibility for the requested one.

In the sorted cyclic unit tape, delete the unit 1. Its neighbors are $W-1$ and 2, so the two cyclic gaps 2 and 1 become one gap 3. Since units 4 and the next unit after 4 are separated by nonunits 5 and 6, $J(W)\ge3$. Thus the punctured unit tape has maximum gap at most $J(W)$. Let its gap word be g. It has odd length because $\varphi(W)$ is even. Its sum is the odd number W, so some gap is odd; the gap from 2 to 4 survives and is even. Hence its parity word is not constant.

Use half-gaps $2g$. For each unit address x in the increasing periodic lift use the odd label $W+4x$. These labels have exactly the proposed half-gaps and are simultaneously coprime to W, because 4 is a unit and each address is a unit. This gives one common address, not a fresh offset in each window. We do not require the labels to be prime or their skipped integers to be composite.

Every difference row of $2g$ is twice the corresponding row of g. The latter row modulo two is obtained by applying $I+S$ repeatedly to the parity word of g, where S is the cyclic shift of the same odd period. The kernel of $I+S$ consists of the constants, and its image is the even-sum subspace. On an odd cycle the nonzero constant is not in that subspace; hence $I+S$ is injective there. The first image of the nonconstant parity word is nonzero, and every subsequent image stays nonzero. Thus every positive-depth row of $2g$ has an entry at least two.

This is a uniform **construction of a false lead for cooling**, not a uniform prime bound. It uses the same mark throughout: puncture one named residue and keep both neighboring gaps; a blind deletion could increase the cap or destroy the odd-cycle property. The archival [punctured mixed-set cap](https://github.com/eliottcassidy2000/math/commit/e30b225d409d9f5f478837b54b78a830aebb4807) and [March staircase phase compression](https://github.com/eliottcassidy2000/math/commit/834df1effe025ada8468e214b50c1be2386ae2af) suggest retaining the deleted location instead of just the resulting size. The [October Syracuse window transfer](https://github.com/eliottcassidy2000/math/commit/d5482d1959b927135bf755b1c1c3af45cdbb9b72) supplies the warning that a local alphabet is not yet a common boundary phase.

For example the construction gives cap/period \(6/7\) for W=15, \(10/47\) for W=105, \(14/479\) for W=1155, and \(22/5759\) for W=15015. These are constructive bounds, not minima.

```js

function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
for(const W of [15,45,105,1155,15015,255255]){
 const units=Array.from({length:W},(_,i)=>i).filter(x=>gcd(x,W)===1);
 const gap=A=>A.map((a,i)=>(i+1===A.length?A[0]+W:A[i+1])-a), J=Math.max(...gap(units));
 const U=units.filter(a=>a!==1), G=gap(U), L=G.length;
 if(!(L&1)||Math.max(...G)>J||!G.some(g=>g&1)||!G.some(g=>!(g&1))||U.some(u=>gcd(W+4*u,W)!==1))throw Error("wheel");
 let t=G.map(x=>x&1);
 for(let j=0;j<2*L&&j<1000;j++){t=t.map((x,i)=>x^t[(i+1)%L]);if(!t.some(Boolean))throw Error("killed");}
 console.log(W,L,J);
}
```
