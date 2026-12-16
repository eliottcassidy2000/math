# Exact symmetric prime brackets around composite Gilbreath midpoints

The [secondary-drift construction](https://github.com/eliottcassidy2000/math/blob/aaca61b83945557c4b57482218300c0527f5fb30/research/gilbreath-multiple-midpoint-probes-free-drift.md) puts multiple primes within o(gap) of a midpoint, but the probes need not be paired across it. On the [exact cap-18 terminal packet](https://github.com/eliottcassidy2000/math/blob/69fc54ed04492a03155ebffdc4704b4a9e2099bf/research/gilbreath-exact-00100-cap-eighteen-prime-admissible-lift.md) at every eighth depth, one can instead require any fixed number r of **exactly symmetric pairs** per gap, all marked endpoints prime, and every true midpoint composite. Arbitrary prime/composite prescriptions on the endpoints of the probe pairs are also possible. There is one secondary spacing B for the whole packet. The pair distances in any gap are
```
(a_j+210 k) B,  0<=k<r,   1<=a_j<=210.
```
The maximum distance is o(gap) along a sequence, without any fixed absolute radius or claimed rate. For a bulk of at least seven marked terms and r≥7, **210 is the sharp minimum common step in the distance multipliers**, even for merely local admissibility of the all-prime bracket endpoints. This is not a statement that gaps themselves are consecutive.

## The residue repair

The marked forms are x+2jA+C_j. The midpoint of gap j is x+(2j+1)A+c_j with c_j=(C_j+C_(j+1))/2. The new forms are that exact midpoint plus or minus (a_j+210k)B. For all depths in question the union of endpoint and midpoint constants is
```
0,2,4,11,18,26,34,52,70,86,102,116,130,140,150,162,174,182,190.
```
It covers all residues modulo each of 2,3,5,7, but misses residues modulo 11,13,17,19 (respectively 9,10,9,13 residues appear). Larger primes miss a residue by cardinality. At primes p≥11 set A=B=0 and choose x avoiding the negatives of the displayed constants. At p=2,3,5,7 set A=0, B=1 and choose x avoiding the negative *marked endpoint* constants, which are admissible. Choose a_j to avoid a_j≡±(x+c_j) mod p. For odd p there are at most two excluded residues; for p=2 the two exclusions coincide. CRT gives representatives 1≤a_j≤210. Changing k does not change these residues.

The prime forms have distinct three-variable linear parts: the coefficient of A fixes j and the endpoint-versus-midpoint parity, and the signed nonzero coefficient of B fixes the probe. To require each exact midpoint composite, choose one auxiliary prime for each midpoint, larger than the number of prime forms and avoiding the finite coefficient coincidences. Its affine zero plane modulo that prime cannot be covered by the intersections with the prime zero planes, each of which contains at most the prime number of points. The same argument works for any probe designated composite, on separate primes. CRT installs these choices without changing other local conditions. The [Green–Tao finite-complexity theorem](https://annals.math.princeton.edu/2010/171-3/p08), with the [Green–Tao–Ziegler inverse theorem](https://arxiv.org/abs/1009.3998), gives arbitrarily large solutions in positive boxes with 0<B<epsilon A/(210r). Every probe lies strictly in its gap for small epsilon. Diagonalizing epsilon yields o(gap). The forced composite values exceed their assigned divisors.

## Why a smaller step cannot serve long packets

Suppose the distances instead have multipliers a_j+s k with the same positive integer step s. At p=3,5,7 the long bulk already forces A=0 mod p. If B=0 as well, the union of marked and midpoint constants fills every residue, making the all-prime endpoint prescription impossible. Thus B≠0. If p does not divide s, r≥p choices of k run through all residues even on just one side of one gap, an obstruction. For p=2 the marked constants are even, and the midpoint constants contain both parities, so B=0 is impossible regardless of the parity of A: the midpoint slope coefficient is always odd. Again two choices of k force 2|s. Therefore 210|s. The construction attains that step without requiring any prime at the midpoint itself.

Replay of the finite residue tests:
```js
const C=[0,0,4,18,34,34,70,70,70,102,130,150,174,190];
const H=C.slice(1).map((x,i)=>(x+C[i])/2);
const mod=(x,p)=>(x%p+p)%p, size=(A,p)=>new Set(A.map(x=>mod(x,p))).size;
for(const p of [2,3,5,7]){
 if(size(C,p)===p||size([...C,...H],p)!==p)throw Error('wheel');
 for(const h of H)if(!Array.from({length:p},(_,x)=>x)
  .some(x=>C.every(c=>mod(x+c,p)!==0)&&Array.from({length:p},(_,a)=>a)
  .some(a=>mod(x+h+a,p)!==0&&mod(x+h-a,p)!==0)))throw Error('pair');
}
if([11,13,17,19].map(p=>size([...C,...H],p)).join()!=='9,10,9,13')throw Error('upper wheel');
```

## Sharp step at short probe counts as well

For L≥7 the exact minimum steps for r=1,2,3,4 are **1,6,30,210**. Monotonicity and the 210 construction give 210 for every r≥4. For the minimality check, at p=3,5,7 the long bulk forces A=0, and the union of endpoint and midpoint residues rules out B=0. Test every nonzero residue of B: the effective multiplier step is sB. At p=2 the parity of A shifts all midpoints together; because both midpoint parities occur, the existence test is unchanged by setting A=0. For each (s,r,p), choose x avoiding the marked residues and test whether each gap has some starting multiplier y such that all r residues y+ks avoid both forbidden signs. Beyond p=7 the previous A=B=0 witness works. CRT and the same nonparallel-forms proof turn all of these local minima into genuine constructions.

Append this to the finite replay:
```js
const range=n=>Array.from({length:n},(_,i)=>i);
function allowed(s,r,p){
 return range(p).some(x=>C.every(z=>mod(x+z,p)!==0)&&
  range(p).slice(1).some(B=>H.every(c=>range(p).some(y=>range(r).every(k=>
    mod(x+c+y+k*s*B,p)!==0&&mod(x+c-y-k*s*B,p)!==0)))));
}
for(const [r,s] of [[1,1],[2,6],[3,30],[4,210]]){
 const first=range(210).map(x=>x+1).find(s=>[2,3,5,7].every(p=>allowed(s,r,p)));
 if(first!==s)throw Error('short progression step');
}

```
