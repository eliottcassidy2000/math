# Wheel-flow search needs one inverse call per residue class, not one per radius phase

[Euler's magnitude-free wheel solver](https://github.com/eliottcassidy2000/abstract-structures/blob/59fa98ecf9d8f4e2b23b8914e35e9d5e2d5386c4/cards/marked-ray-escape/gilbreath-wheel-span-flow-magnitude-free.md) handles a fixed vector of prefix residues and a fixed radius phase. The radius phase can be *removed from the inverse search*. The prefix phases themselves have a separate finite count that can be computed prime by prime before any flow.

## One inverse solve and a sparse radius-phase refinement

Fix the conserved-span quotient, a prefix residue assignment rho modulo W, and the marked row to break. For k=Wq+a with 0≤a<W, let the test be **feasible AND reaches the margin**. It is monotone in the full physical radius k, including when earlier radii were infeasible. In a given q-block, a test succeeds somewhere iff it succeeds at a=W−1. Therefore run the magnitude-free inverse algorithm *only at that top phase*. Its first successful q is the first successful block. If there is none, this prefix class is ruled out with one inverse solve. Otherwise refine only at that returned q.

For difference Delta=rho_head−rho_tail, the variable caps at this q are q+floor((a−Delta)/W) and q+floor((a+Delta)/W); the positivity cap is independent of a. So the variable bounds can change only at a=Delta mod W or a=−Delta mod W, plus the initial a=0. At most 2r+1 candidates exist for r drivers, however large W is. Compare the marked margin only on these phases; a binary search uses O(log(r+1)) ordinary fixed-radius feasibility/flow tests. The chosen witness decodes as usual. If all rows are of interest, take the earliest q across their inverse solves, then refine only rows attaining that q. This does not remove the prefix-residue search.

## Size the residue search by counting missed residues

Ignore p=2 when all offset labels are even relative to their starting prime; its condition is automatic. For an odd wheel prime p and each prefix component v, keep the set A_v of its unperturbed full offset residues. The correction 2rho_v is a free translation modulo p because 2 is invertible. Put v_0 for the anchored component, whose correction is zero. If any component already covers all p residues, reject the wheel class entirely. If the sum of the within-component distinct-residue cardinalities is less than p, that prime is automatic.

For any nonempty J contained in the complement of A_(v_0), the number of component assignments missing **all** j in J is

    product_(v != v_0) [ p - |J - A_v| ].

Indeed a component's translated set avoids J iff its translation avoids the forbidden difference set J−A_v, independently for this chosen J. Inclusion-exclusion over potential missed residues gives the exact number of admissible assignments at p. Product over primes gives the exact CRT size of the retained prefix search. This counts wheel admissibility **before** imposing gap positivity and the physical radius; some retained classes may be infeasible or fail the comparison at every radius. For enumeration without duplicates, process a chosen smallest missed residue per p and reject any assignments with a smaller one still missing.

### A situated seven-prime example

Take consecutive primes (23,29,31,37,41,43,47), fixing the first, fourth and last offsets. The anchored component's offsets are (0,14,24); four singleton components vary. The wheel primes 3,5,7 retain 16, 541 and 2401 assignments respectively, for **20,783,056** residue classes instead of 105^4=121,550,625 raw assignments. At 7 the within-component cardinality bound already makes the condition automatic. This demonstrates which wheel part still costs work. It is not a count of prime block realizations or a next-gap estimate.

Archive moves: [the lonely-set Euler characteristic certificate](https://github.com/eliottcassidy2000/math/blob/aa912321193ea971a20cda1e38685ed9230b483e/07-reflections/certifying-cohomology-the-lonely-set-euler-characteristic-is-the-hard-side-certificate-and-the-spine-goes-generic-opus-20260701.md) suggested counting the union of witnesses with all overlap corrections; [the transitive transfer spectrum](https://github.com/eliottcassidy2000/math/blob/12ff3aac5ab45ed05f8948575a9f0e2242a8971b/04-computation/transitive_eigenvalue_formula.py) suggested separating the quantized phase from the continuous parameter; the [odd/even Bott archive](https://github.com/eliottcassidy2000/math/blob/213cb7cab8e187f5b9bc7615ec962cca1a65b21e/04-computation/even_odd_s90am.py) suggested removing a residue factor only after proving it is forced throughout the frame. The latter is precisely why p=2 is safely absent here.

Replay tests 512 local class counts against direct enumeration and 32,796 individual radius phases against their compressed representatives, with the seven-prime census as a fixture.

```js
function count(p,sets){
 const sig=sets.map(A=>[...new Set(A.map(x=>(x%p+p)%p))]), C=[];
 for(let i=0;i<p;i++)if(!sig[0].includes(i))C.push(i);
 let total=0;
 for(let z=1;z<1<<C.length;z++){
  let J=[];for(let j=0;j<C.length;j++)if(z>>j&1)J.push(C[j]);
  let prod=J.length&1?1:-1;
  for(const A of sig.slice(1)){
   const U=new Set();for(const j of J)for(const a of A)U.add((j-a+p)%p);
   prod*=p-U.size;
  }
  total+=prod;
 }
 return total;
}
function brute(p,sets){
 let ans=0;
 function go(i,seen){
   if(i===sets.length){if(seen!==(1<<p)-1)ans++;return;}
   for(let r=0;r<(i===0?1:p);r++){let m=seen;for(const x of sets[i])m|=1<<((x+r)%p);go(i+1,m);}
 }go(0,0);return ans;
}
let seed=419;const rand=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>7)%m);
let nc=0,nb=0;
for(let j=0;j<512;j++){
 const p=[3,5,7][rand(3)],v=2+rand(4),A=Array.from({length:v},()=>Array.from({length:1+rand(5)},()=>rand(p)));
 if(count(p,A)!==brute(p,A))throw Error("IE");nc++;
 const W=2+rand(130), rho=Array.from({length:2+rand(19)},()=>rand(W)),q=rand(20), E=[];
 for(let i=1;i<rho.length;i++)E.push(rho[i]-rho[i-1]);
 const C=[...new Set([0,...E.flatMap(x=>[(x+W)%W,(-x+W)%W])])].sort((x,y)=>x-y);
 const sig=a=>E.flatMap(x=>[q+Math.floor((a-x)/W),q+Math.floor((a+x)/W)]).join();
 for(let a=0;a<W;a++){const b=C.findLast(t=>t<=a);if(sig(a)!==sig(b))throw Error("breakpoints");nb++;}
}
const P=[23,29,31,37,41,43,47];
const example=[3,5,7].map(p=>count(p,[[0,14,24],...P.filter((_,i)=>![0,3,6].includes(i)).map(x=>[x-P[0]])]));
if(nc!==512||nb!==32796||example.join()!=='16,541,2401')throw Error('census');console.log({nc,nb,example,all:example.reduce((a,b)=>a*b,1)});
```
