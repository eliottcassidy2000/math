# A synthetic wall anchored at 2 with equal moments but unequal odd apices

For any fixed finite moment cutoff m≥1 and integer modulus M≥1, and every sufficiently large dyadic depth n, there are two increasing integer tapes starting with 2,3, then all odd, with the following properties.

* Their gaps agree pointwise modulo M (even if M is a power of 2) and have identical indexed moments of degrees 0 through m−1.
* The union of both tapes omits a residue at every **odd** prime. Their odd tails also jointly omit a residue at 2.
* One apex is exactly 1 and the other is odd and at least C−1, for a constant C≥6 divisible by M. The gaps are O_(m,M)(n).

This is an anchored variant of the [unanchored unit-apex witness](https://github.com/eliottcassidy2000/each-problem/blob/8454516c3f0a699e4fda799df40027f01bd17763/gilbreath/unit-dyadic-apex-with-linear-gaps-and-finite-moment-alias.md). At the anchor, parity of the actual apex is always odd, so the original parity separation cannot suffice. Instead retain Rule 90 on a **rounded quotient** that still distinguishes height.

## One exceptional column

Write D for forward absolute differences and R_C(x) for rounding x/C to the nearest integer. If an input row has left entry within 1 of a multiple of C, and all other entries are multiples of C, the same holds in the next row. For C>2,
```
R_C(D row) = D(R_C(row)).
```
For a comparison not involving the first entry this is equality by scaling. Otherwise, write the signed difference as Cq+e with |e|≤1. Its absolute value lies within 1 of C|q|, so rounds to |q| even if q=0. By induction the rounded quotient evolves by the **exact integer** absolute difference rule; only then reduce it modulo 2.

## The two tapes

Let L=lcm(M, all odd primes at most 2m+3), and C=2L. The baseline full gaps, indexed 0 through n, are a₀=1, aᵢ=Ci for i≥1. Starting at 2 gives the odd labels 3+C i(i+1)/2 for i=0,…,n. The first difference row is (C−1,C,C,…), the second is (1,0,0,…), and the apex is 1.

Put bᵢ=aᵢ+C cᵢ with
```
Σ cᵢ zⁱ = z^(n−m)(z−1)^m.
```
The gaps are positive when n−m exceeds the largest binomial coefficient. Applying (z d/dz)^j and evaluating at 1 proves the moment match for j<m. The gap and label residues agree mod M, including all requested 2-adic digits. All additions occur at the end and sum to zero; exactly m cumulative labels change. All odd primes p≤2m+3 divide C, so the union of both label tapes uses only 2 and 3 at those primes. For larger odd p, the baseline odd-label quadratic uses at most (p+1)/2 residue classes, or just one if p divides C. The anchor and all edits can add at most m+1 classes in total, less than (p−1)/2, so at least one common residue is still omitted.

The quotient of the modified gap row has first entry 0 and last entry n+1. Since D modulo 2 is I+shift, dyadic depth n reads only those two endpoints. Thus the rounded modified apex is odd, in particular at least 1. The original apex differs from C times that quotient by at most 1; therefore it is at least C−1. Both original apices are odd because the first gap is odd and every other gap is even. This argument permits arbitrarily strong fixed congruence observations; increasing C keeps all low digits while increasing the guaranteed separation.

The tape labels are not claimed prime. In fact the small-wheel proof deliberately permits one used residue to be zero, and many later labels can be composite. The result separates a prime-2 *anchor and parity condition*, finite moments and shared admissibility from actual prime survival at the fixed anchor. It neither provides a consecutive-prime example nor bounds actual prime gaps.

## Exact replay

```js
function replay(m,M,n){
 const ps=[...Array(2*m+4).keys()].filter(p=>p>=3&&p%2&&![...Array(Math.floor(Math.sqrt(p))+1).keys()].slice(2).some(q=>p%q===0));
 let L=M;for(const p of ps)if(L%p)L*=p;
 const C=2*L,c=Array(n+1).fill(0);let ch=1,B=0;
 for(let j=0;j<=m;j++){c[n-m+j]=((m-j)%2?-1:1)*ch;B=Math.max(B,ch);ch=ch*(m-j)/(j+1);}
 if(n<=m+B+2||(n&(n-1)))throw Error('depth');
 const S=C,a=Array.from({length:n+1},(_,i)=>i?S*i:1),b=a.map((v,i)=>v+C*c[i]);
 const fold=x=>{x=[...x];for(let h=x.length-1;h;h--)for(let i=0;i<h;i++)x[i]=Math.abs(x[i+1]-x[i]);return x[0];};
 const off=a=>{let y=[2];for(const v of a)y.push(y.at(-1)+v);return y;};
 const us=off(a),vs=off(b);
 for(let p=3;p<=2*n+4;p+=2)if(![...Array(Math.floor(Math.sqrt(p))+1).keys()].slice(2).some(q=>p%q===0)&&new Set([...us,...vs].map(x=>x%p)).size===p)throw Error("cover "+p);
 for(let j=0;j<m;j++)if(c.reduce((s,x,i)=>s+BigInt(x)*BigInt(i)**BigInt(j),0n))throw Error("moment");
 const A=fold(a),B0=fold(b);if(A!==1||B0<C-1||B0%2!==1||Math.round(B0/C)%2!==1)throw Error([A,B0,C]);
 return [m,M,n,C,A,B0];
}
const cases=[replay(1,1,16),replay(4,9,64),replay(4,64,64)];
if(cases[0].at(-1)!==29||cases[1].at(-1)!==6929||
 cases[2][3]%64||cases[2].at(-1)<cases[2][3]-1)throw Error(JSON.stringify(cases));
```
