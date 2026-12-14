# Five-prime collisions at the sharp gap cap: the complete even-precision frontier

The [sharp largest-gap theorem](https://github.com/eliottcassidy2000/math/commit/cc6f2d40b91ca8ea712f38999a6c9f443da96836) supplies the first objective. The [unrestricted span barrier](https://github.com/eliottcassidy2000/math/commit/2792fe483b804803cb7878d3399658d3abb63bae) treats a different objective. Here minimize the larger numerical span **subject to attaining the sharp largest-gap cap**, and classify all admissible pairs at that cap for even precision.

Put \(M=2^k=4s\) with even \(k\ge4\), and \(L=2s+1\). Consider two five-prime shapes for primes greater than 5, meaning four positive half-gaps per window. Require ordered residues to agree mod M, half-gaps at most L, both penultimate rows in \(\{0,2\}^2\), and opposite apices.

For \(s\ge16\), up to reversal and exchange of the two windows, **every** pair of admissible shapes is one of
\[
 (v,s+2,c,d)\quad\text{or}\quad(d,v,s+2,c), \qquad v=1\ \text{versus}\ v=L,
\]
where \(c\in\{3,L\}\); the same placement, c and d are used in both windows. If \(s\equiv1\pmod5\), only \(d=s+4\) is allowed. If \(s\equiv4\pmod5\), both \(d=s+2\) and \(d=s+4\) are allowed. These are respectively four and eight inequivalent pairs of admissible integer shapes. All can be promoted to matching actual consecutive-prime windows **conditional on Dickson**, not unconditionally.

The lexicographic minimum of the larger numerical span at this fixed largest-gap cap is therefore
\[
 \begin{cases}
 2M+20,&s\equiv1\pmod5,\\
 2M+16,&s\equiv4\pmod5,\ s\ge16,\\
 40,&s=4\quad(M=16).
 \end{cases}
\]
The unconditional mod-64 example in the sharp-gap theorem already attains its 148 span. The mod-16 exceptional optimum 40 is unconditional too: the windows start at **72,869** and **76,213** and use half-gaps \((1,6,3,2)\) and \((9,6,3,2)\). In particular the span bound is not claimed for pairs that allow an even larger individual gap.

## Finite classification from one changed penultimate slot

At cap L a changed raw half-gap must swap 1 and L. Choose a penultimate slot that changes. In its triple the outer swap statuses differ, since swapping exactly one input of a first difference reflects it in \(s\), and swapping both or neither leaves it alone. Reverse the full windows if necessary so the changed outer gap is the first in the triple. The middle cannot swap, as that gives a first difference 0 or \(2s\) rather than \(s\pm1\). Write the triple as \((v,b,c)\), \(v=1\) versus L. As in the largest-gap proof, \(b\in\{s,s+2\}\).

Since \(s\equiv1\pmod3\), relative to the prime just after v the first site lies at \(-1\equiv2\) in the low-gap window, and the following common sites include 0 and b. Thus \(b=s\) is impossible mod 3, and \(b=s+2\equiv0\). The two first distances from v to b are \(s+1\) and \(s-1\). The common c has distance one of these from b, hence \(c\in\{1,3,L\}\). The choice 1 puts the following site at \(b+c\equiv1\) mod 3 and is forbidden in the low-gap window.

If the remaining raw gap d is appended after the triple, the first distance \(|c-d|\) must be \(s-1\) or within 2 of it; the reason is the cap on the other penultimate slot and \(|b-c|=s-1\). For \(c=3\) and \(s\ge16\) only the positive-side choices of d remain, giving \(s,s+2,s+4\). For \(c=L\) only the negative-side choices remain, giving the same set. If d is prepended, in the low-gap window \(d-1\) must equal \(s+1\) or be within 2 of it, giving exactly the same three choices. None of these d values is 1 or L, so d cannot swap. In either placement \(d=s\equiv1\pmod3\) makes the low-gap window hit all three classes. The other two choices meet the cap and give opposite apices by direct substitution; their modulo-3 suffixes miss a class.

Only modulus 5 remains, because the physical offsets are even and primes at least 7 cannot be fully covered by five sites. For \(s\equiv1\pmod5\) put \(b=3,c=3,L=3\) modulo 5. If \(d=s+2\equiv3\), the high-gap word has four successive steps 3 in **either** placement, covering all five classes. If \(d=s+4\equiv0\), one step is 0 in either word, and the tuple misses a class. For \(s\equiv4\), the low/high v values are 1 and 4, b is 1, c is either 3 or 4, and d is either 1 or 3. A direct check of the eight placements and choices (replay below) shows all shapes miss a class. In the \(s=4\) exceptional case only the append case with \(c=3\) can add a small positive choice: \(d=3-(s-3)=2\), admissible and with the desired cap. All other shapes are as already listed. Minimizing the sum of the larger gap word then amounts to choosing \(c=3\) and the smallest allowed d; the numerical span is twice this sum.

Conditional realizability follows by applying the established [residue-fixed CRT isolation](https://github.com/eliottcassidy2000/math/commit/4d9b19e6e942f69c69c9c9091655beb768c294bc) to each admissible shape with the same prescribed odd start class. The argument does not assert that all 48 signed-step residue keys from the [uncapped key filter](https://github.com/eliottcassidy2000/abstract-structures/commit/3156d9e3ca5127c1ec1f72478fafb529c03ec389) reach the optimum.

```js
const residues=(a,p)=>{let z=0;return new Set([0,...a.map(x=>z=(z+x)%p)]).size;};
for(const s of [4,16,64,256]){
 const L=2*s+1;
 for(const c of [3,L])for(const d of [s+2,s+4])for(const left of [false,true]){
  const tape=v=>left?[d,v,s+2,c]:[v,s+2,c,d];
  const yes=[1,L].every(v=>residues(tape(v),5)<5);
  if(yes!==(s%5===4||d===s+4))throw [s,c,d,left];
 }
}
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>1;};
const sites=(x,a)=>[x,...a.map(y=>x+=2*y)];
let p=sites(72869,[1,6,3,2]),q=sites(76213,[9,6,3,2]);
for(const a of [p,q]){
 const all=[];for(let x=a[0];x<=a[4];x++)if(prime(x))all.push(x);
 if(String(all)!==String(a))throw a;
}
if(p.some((x,i)=>x%16!==q[i]%16)||q[4]-q[0]!==40)throw [p,q];
console.log({p,q});
```

