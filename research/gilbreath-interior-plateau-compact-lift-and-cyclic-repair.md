# A compact-lift test and exact repair price for binary Gilbreath plateaus

The [actual-prime two-level inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/f95fdba98901ccaedfc3b2047ca58684dfe9edf0/research/gilbreath-actual-prime-plateau-sparse-inverse-weight-spectrum.md) and [one-sided sparse formula](https://github.com/eliottcassidy2000/math/blob/76dc18a385d5ab62547d4deac5648f0278888280/research/weil-gilbreath-plateau-unique-minimum-binary-ancestor.md) reconstruct plateaus inside marked two-level collars. The **two-sided** question has a sharp extra condition. A plateau can have a sparse local inverse yet cannot be extended as an isolated pulse unless its two ends agree modulo the folding width. The minimum number of output edits to repair the compact lift is an exact cycle problem.

## Infinite row: the residue charge and minimum repair

Work over F₂ on finitely supported Laurent polynomials. On a two-level collar, q−1 folds for q=2^k are convolution by the q-term interval polynomial S=1+z+⋯+z^(q−1), up to a translation. A prescribed finite output Y has a finitely supported inverse precisely if

    (1+z)Y ≡ 0 mod (1+z^q).

This is cancellation of S in the Laurent polynomial domain, since (1+z)S=1+z^q. Thus mark the starts and ends of all runs of ones, reduce their endpoints modulo q and take XOR in each residue. The full zero test keeps the q bins, not just the automatically even total. If it passes, the finite inverse is unique.

Flipping the output bit at i toggles the two charge bins i and i+1 mod q. Therefore a repair is a T-join on C_q, where T is the nonzero charge set. There are exactly two parity solutions for the edges of the cycle; they are complements (for q=2 use the two parallel edges). A chosen edge class can be repaired at its cheapest allowed output position, independently of the other classes; if absent give it infinite cost. This gives an exact weighted repair rule. For a single pulse of length ℓ, a compact inverse exists iff q divides ℓ; otherwise the minimum number of output flips is min(ℓ mod q, q−(ℓ mod q)), the shorter distance between the two endpoint marks. This is a finite edit certificate within the two-level binary model, not a rule for changing primes.

## Finite row: exact cost of hiding the mismatch on the boundary

Take an output of length L with one strictly interior plateau [a,b), 1≤a<b<L, and input length M=L+q−1. The lifted recursion is x_(i+q)=x_i XOR y_i XOR y_(i+1), with even seed parity. Only strands r=(a−1) mod q and s=(b−1) mod q have a change. If r=s the unique minimum is (b−a)/q high cells, exactly the finite pulse above. If r≠s, let n_j=floor((M−1−j)/q)+1 and w(k)=floor((M−k)/q). The exact minimum is

    min(w(a)+w(b), n_r+n_s−w(a)−w(b)).

The two terms are realized by seeding both marked strands 0 or both 1 respectively, leaving the neutral strands at zero. They are the only minimizers, with two precisely in a tie. To see why a neutral strand cannot help, each marked strand has both an initial and final nonempty segment. Neutral lengths differ from marked lengths by at most one. An odd choice on the neutral strands must pay at least n_j−1 to avoid flipping some marked strand j, but flipping that marked strand costs at most n_j−2. An even nonempty choice on neutral strands can simply be dropped. In the same-strand case, its positive run lies strictly between two nonempty ends, so flipping its seed and one neutral seed cannot beat the seed-zero pulse.

For example at q=8 a length-19 interior plateau [24,43) in L=64 costs 8 high cells; moving it to [56,75) in L=128 costs 16. Both can instead be compactified by trimming three endpoint cells, yielding an isolated length-16 plateau with two high marks. This separates local inverse complexity from distance to a compactly liftable output.

## Actual boundary check

Extending the supporting prime search past both ends of each of the three published examples shows that **each first two-level collar is already maximal at that depth**, even before applying its final folds. The immediate outsider values at the two ends are:

```
depth 120, levels {1,14}:  0 and 13
depth  36, levels {1,15}:  0 and 0
depth 172, levels {1,7}:   2 and 0
```

The last row's odd-divisibility label is 3, though its output value is 6. The middle row is the first positive fringe example where the observed five-cell pulse is clipped at the right: its two original high positions 20,24 yield the visible output at indices 17–21. As a binary extension with zero continuation of all *input marks*, the two full width-four output pulses would occupy 17–24; the extra three cells are not claimed for the real primes. In particular the compact-lift obstruction is a useful tell that the right seam cannot be forgotten.

## Replay of the finite formula and the prime fringes

```js
const minimum=(q,L,a,b)=>{const M=L+q-1;const r=(a-1)%q,s=(b-1)%q;if(r===s)return [(b-a)/q,1];const n=j=>Math.floor((M-1-j)/q)+1,w=k=>Math.floor((M-k)/q);const z=w(a)+w(b),u=n(r)+n(s)-z;return [Math.min(z,u),1+(z===u)]};
const totals=[];
for(const q of [2,4,8]){let checks=0;
 for(let L=3;L<=22;L++)for(let a=1;a<L-1;a++)for(let b=a+1;b<L;b++){
  const y=Array.from({length:L},(_,i)=>+(a<=i&&i<b));let min=Infinity,t=0;
  for(let s=0;s<1<<q;s++){
   const x=Array.from({length:q},(_,i)=>s>>i&1);if(x.reduce((p,v)=>p^v))continue;
   for(let i=0;i<L-1;i++)x.push(x[i]^y[i]^y[i+1]);
   const z=x.reduce((p,v)=>p+v);if(z<min){min=z;t=0}if(z===min)t++;
  }
  if([min,t].join()!==minimum(q,L,a,b).join())throw Error("minimum");checks++;
 }
 totals.push(checks);
}
if(totals.join()!=="1540,1540,1540")throw Error("total");
const prime=n=>{if(n<3)return n===2;if(!(n&1))return false;for(let k=3;k*k<=n;k+=2)if(!(n%k))return false;return true};
const C=[[464298727,464301349,120,0,13],[593766763,593768237,36,0,0],[709205177,709208911,172,2,0]];
for(const [lo,hi,d,left,right] of C){
 const P=[];for(let n=lo-5001;n<=hi+5001;n++)if(prime(n))P.push(n);
 let A=P.slice(1).map((v,k)=>(v-P[k])/2);
 for(let i=0;i<d;i++) A=A.slice(1).map((v,k)=>Math.abs(v-A[k]));
 if(A[P.indexOf(lo)-1]!==left||A[P.indexOf(hi)-d]!==right)throw Error("fringe");
}
```
