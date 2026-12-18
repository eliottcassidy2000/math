# Exact limiting collars for full eligible Collatz forks through depth six

The [three-generation collar](https://github.com/eliottcassidy2000/abstract-structures/blob/e5bb0ecadbd4c2f3c85f0273b80dbbe8588f7c8f/abstract-concepts/collatz-three-generation-eligible-fork-sharp-collar.md) admits a dynamic-programming extension: no need to enumerate whole binary tree stencils. Here *limiting* means optimal as the positive odd root tends to infinity. All vertices must be odd, distinct, and prime to 3. The ordinary finite-height infimum may be different: depth two already exhibits that phenomenon. The two signed rails have the same limiting optimum by [root-residue reflection](https://github.com/eliottcassidy2000/abstract-structures/blob/e8785705eb31668f0acfb5b5fb56b0c7cbeefb10/concepts/same-address-descent/signed-finite-tree-collar-compiler.md).

| Depth | Vertices | Optimal limiting max/min |
|---:|---:|---:|
| 1 | 3 | 4 |
| 2 | 7 | 64/3 |
| 3 | 15 | 1024/9 |
| 4 | 31 | 32768/27 |
| 5 | 63 | 524288/81 |
| 6 | 127 | 16777216/243 |

The depth-four optimum uses plus root classes 38, 110, 173, 200 mod 243. Depth five retains two plus classes, 443 and 659 mod 729. These are classes for optimizing the limiting slope ratio, not assertions about finite minimizers. Take the negative classes on the minus rail and select positive odd representatives.

## Recurrence and exact depth bound

For depth ceiling D, measure slopes in units 1/3^D. A state at depth d records cumulative exponent H and vertex residue v modulo 3^(D+1-d); its slope numerator is 2^H 3^(D-d). At a fixed slope floor L, the state value is the smallest possible subtree maximum, or infinity if no such subtree is eligible. For each integral child, recurse with the divided residue and its new exponent. The value is the maximum of the current slope and the *second-smallest* of the feasible child maxima with distinct edge exponents. This choice suffices because admissibility below each child is already fixed by the same root residue. Picking a unique cheapest child alone could not certify a fork. A leaf is eligible precisely if its residue is nonzero mod 3 and the floor is met.

Run over possible floors L<=3^D and root residues modulo 3^(D+1). Each returned ratio U/L is an upper bound for an actual asymptotic fork: the congruences hold on the root progression, positivity holds eventually, and the distinct stencil represents distinct sites for all sufficiently large roots. Across different depths, slopes cannot agree by unique factorization. Within the same depth, two distinct inverse words cannot prescribe the same integer for a positive odd root: deterministic forward dynamics recovers its trailing path, including each valuation. Hence there is no hidden same-depth collision. Conversely every eligible stencil carries its root residue and its true minimum slope, so is among the states of the calculation when the exponent cutoff is adequate.

The code uses H<=25. After finding a feasible R=U/L, any stencil with slope ratio at most R has maximum slope at most R (the root has slope one), so at depth d its exponent has 2^H<=R·3^d<=R·3^D. The replay checks R·3^D<2^26 for every displayed row. Thus the cutoff cannot eliminate a smaller ratio, including on the minus rail.

Three archive links are exact at this scale. The [Moore branching card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/moore-cycle-vs-branching/archive-notes.md) distinguishes one cheap child from a full fork, which is the second-minimum step. [Same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) requires a consistent residue instead of separately optimized child marks. The [4 and 27 cubic card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cubic-discriminant-norm-slice/archive-notes.md) suggests a typed comparison: here powers of 4 are parity-compatible inverse spacing, while powers of 3 are depth denominators; the Sylvester/discriminant roles are different and supply no collar theorem.

## Exact JavaScript replay

```js
function collar(D,Hmax){
 const P=Array.from({length:D+2},(_,j)=>3**j),R=P[D],M=P[D+1];let out=null;
 const floors=[...new Set(Array.from({length:D+1},(_,d)=>Array.from({length:Hmax-d+1},(_,j)=>2**(d+j)*P[D-d])).flat())].filter(v=>v<=R).sort((a,b)=>a-b);
 for(const L of floors){const memo=new Map();
 function dp(d,h,v){
   const key=(d*(Hmax+1)+h)*M+v;if(memo.has(key))return memo.get(key);
   const s=2**h*P[D-d];let res=Infinity;
   if(s>=L&&v%3){
    if(d===D)res=s;
    else {
      let first=Infinity,second=Infinity,w=2*v%P[D+1-d];
      for(let a=1;h+a<=Hmax;a++){
       if(w%3===1){let q=dp(d+1,h+a,(w-1)/3);if(q<first){second=first;first=q;}else if(q<second)second=q;}
       w=2*w%P[D+1-d];
      }
      res=Math.max(s,second);
    }
   }
   memo.set(key,res);return res;
 }
 for(let v=1;v<M;v++){
  const U=dp(0,0,v);if(!Number.isFinite(U))continue;
  if(!out||U*out.L<out.U*L){out={L,U,roots:[v],r:U/L};}
  else if(U*out.L===out.U*L&&L===out.L)out.roots.push(v);
 }}
 return out;
}
const rows=Array.from({length:6},(_,d)=>collar(d+1,25));
const expected=[[2,8],[6,128],[18,2048],[54,65536],[162,1048576],[486,33554432]];
for(let i=0;i<6;i++){
 const {L,U}=rows[i];
 if(L!==expected[i][0]||U!==expected[i][1]||U*3**(i+1)>=L*2**26)
   throw Error("unexpected or insufficient exponent cutoff");
}
console.log(rows);
```

This calculates a genuine integer preimage-tree asymptote, not the width of a positive Collatz cycle.
