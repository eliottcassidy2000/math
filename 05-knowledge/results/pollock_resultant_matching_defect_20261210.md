# A matching formula for the Pollock cross-resultant, and the sharp content floor

2026-12-10 · cauchy

Let \(x,y\) be two internally distinct, mutually disjoint centered five-tuples of integers with equal quadratic and cubic moments. Write \(P_x-P_y=\lambda T+\mu\), \(c=\gcd(\lambda,\mu)>0\). Write \(D=\prod_{i,j}|x_i-y_j|\) for the absolute cross-resultant, \(V=|\prod_{i<j}(x_i-x_j)(y_i-y_j)|\) for the internal Vandermonde product, \(L=\operatorname{lcm}_{i,j}|x_i-y_j|\), and \(M=\operatorname{lcm}_{\pi\in S_5}\prod_i|x_i-y_{\pi(i)}|\). Then
\[
D\mid VM,\qquad L\mid M\mid Lc^4.
\]
There is an exact formula for the quotient \(VM/D\) prime by prime. The exponent four cannot be lowered even when all signed cross gaps are distinct and no pair sums match. Separately the fixed content is at least \(36\) in the divisibility sense, and this too is sharp in that restricted class. These are restrictions on the difficult collisions from the [pair-sum and gap reduction](pollock_collision_pair_sum_and_gap_pruning_20261210.md), not an asymptotic estimate for how many there are.

## The exact defect

For a prime \(p\), at depth \(h\ge1\), let \(a_B,b_B\) count the two tuples in a residue ball \(B\bmod p^h\). Directly,
\[
v_p(D)-v_p(V)
 =\sum_{h,B}\big(a_B b_B-\tbinom{a_B}{2}-\tbinom{b_B}{2}\big)
 =\sum_{h,B}\left(\min(a_B,b_B)-\tbinom{|a_B-b_B|}{2}\right).
\]
For this prime, a single matching maximizes the number of matched pairs lying together at *every* depth. Construct it from the finest residue balls upward: match as many unmatched vertices of opposite sides as possible in each ball after pairing its descendants. The number of pairs with both vertices in a ball is then exactly \(\min(a_B,b_B)\). At the root equal sizes let the matching be completed. Summing over depths converts the survival length of a pair into \(v_p(x_i-y_j)\). Any other matching achieves no larger sum since it cannot beat the optimum at any depth. Thus
\[
v_p(VM/D)=\sum_{h,B}\tbinom{|a_B-b_B|}{2}.
\]
The maximizing matching need not be the same at different primes. The least common multiple over matchings is the quantity for which this formula is exact; taking the largest numerical matching product instead would not have this property.

By the [weighted pencil crossing identity](pollock_collision_pair_sum_and_gap_pruning_20261210.md), two cross edges in distinct rows and columns have gcd dividing \(c\). For each prime \(p\), a matching contains at most one gap whose valuation exceeds \(a=v_p(c)\). Thus \(v_p(M)\le v_p(L)+4a\); \(v_p(M)\ge v_p(L)\) because any edge extends to a full matching. This combines the local star restriction, also used for [the exact reconstruction from clipped margins](pollock_cross_gap_margin_reconstruction_20261210.md), with internal residue multiplicities rather than neglecting those multiplicities. For a check of sharpness take \(x=(-63,-33,2,32,62)\), \(y=(-64,-22,-15,47,54)\), \(p=11\). Both tuples are squarefree mod 11, with the same five residues; every one of the five corresponding gaps has valuation exactly one. Computation gives \((\lambda,\mu)=(-579744,-61852032)\) and \(c=9504\), hence \(v_{11}(D)=5\), \(v_{11}(V)=0\), \(v_{11}(L)=v_{11}(c)=1\).

## The 2- and 3-adic floors

Put \(\Delta p_j=\sum_i x_i^j-\sum_i y_i^j\); Newton's identities at equal moments through degree three and zero first moment give \(\lambda=-\Delta p_4/4\), \(\mu=-\Delta p_5/5\). The sign of the latter uses constant term \(-e_5\).

At 2, each tuple has an even number of odd entries, and their counts agree mod 4 by the square identity. If they differ, one has zero odds and the other has four. For the latter let \(t\) be the unique even entry. Cubes sum to zero modulo 8 on the all-even side; on the four-odd side the cubic sum is \(-t\bmod8\), since odd \(u^3\equiv u\bmod8\). Thus \(8\mid t\), and its side has square sum \(4\bmod8\). But the other side has an even number of entries \(2\bmod4\) by centering, so its square sum is \(0\bmod8\), a contradiction. The equal odd counts yield \(\Delta p_4\equiv0\bmod16\). Also \(u^5-u^3\) is always divisible by 8, giving \(8\mid\mu\).

At 3, write each entry \(r+3k\) with \(r\in\{-1,0,1\}\). The signed counts \(\sum r\) lie in \(\{-3,0,3\}\) by centering and agree modulo 9 by equality of the cubes, hence agree exactly. The counts of units agree modulo 3 by the square identity, and modulo 2 by the equal signed counts. They therefore agree exactly (each is between 0 and 5). Now \((r+3k)^4\equiv2(r+3k)^2-r^2\bmod9\) for all three residues, implying \(9\mid\lambda\). At units, the cube mod 27 equals \(r+9k\), while the fifth power mod 9 equals \(r+6k\); both vanish at nonunits in those moduli. Equality of cubes mod 27 first fixes the sum of \(k\) over the units modulo 3. Equality of fifth powers mod 9 follows, giving \(9\mid\mu\).

Altogether \(36\mid\lambda\), \(72\mid\mu\), so \(36\mid c\). The contact-free example \(x=(-29,-12,2,19,20)\), \(y=(-30,-10,5,10,25)\) gives \((\lambda,\mu)=(50724,110520)\) and \(c=36\); the content floor is sharp without assuming any collision occurs in every local class.

## Replay and archive transfers

The code audits the exact quotient, \(v_p(M)\le v_p(L)+4v_p(c)\), and the two coefficient floors on all 1,208 strict disjoint contact-free pairs at \(R=64\), checking 37,448 pair/prime instances. All arithmetic stays exact within the displayed small boxes. High powers beyond \(2R\) cannot contain a nonzero within- or cross-gap in these checks.

```js
function audit(R) {
 const bins=new Map(), perms=[];
 (function perm(a=[], b=[0,1,2,3,4]) {if(!b.length)perms.push(a);else for(const v of b)perm(a.concat(v),b.filter(w=>w!==v));})();
 const primes=Array.from({length:2*R-1},(_,i)=>i+2).filter(x=>Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(y=>x%y));
 const val=(a,p)=>{ let k=0; while(!(a%p)){a/=p;k++;} return k; };
 const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
 const power=(x,d)=>x.reduce((a,t)=>a+t**d,0);
 const marked=(x,y)=>{
   const s=new Set(),g=new Set();
   for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){s.add(x[i]+x[j]);g.add(x[j]-x[i]);}
   for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(s.has(y[i]+y[j])||g.has(y[j]-y[i]))return true;
   return false;
 };
 let pairs=0,checks=0,sharp=null,contentGcd=0,minC=null;
 for(let a=-R;a<=R;a++)for(let b=a+1;b<=R;b++)
 for(let c=b+1;c<=R;c++)for(let d=c+1;d<=R;d++){
   const e=-a-b-c-d;if(e<=d||e>R)continue;
   const x=[a,b,c,d,e], key=power(x,2)+','+power(x,3);
   const bin=bins.get(key);if(!bin){bins.set(key,[x]);continue;}
   for(const y of bin) {
     if(y.some(t=>x.includes(t))||marked(x,y))continue;
     const evalY=t=>y.reduce((v,u)=>v*(t-u),1);
     const lam=(evalY(x[0])-evalY(x[1]))/(x[1]-x[0]), mu=-evalY(x[0])-lam*x[0];
     const c0=gcd(lam,mu); ++pairs; contentGcd=gcd(contentGcd,c0); if(c0&&(!minC||c0<minC.c0))minC={x,y,lam,mu,c0}; if(lam%36||mu%72)throw new Error('content');
     for(const p of primes){
       const h=x.map(s=>y.map(t=>val(s-t,p)));
       const v=h.flat().reduce((s,t)=>s+t,0);
       const l=Math.max(...h.flat()), a0=val(c0,p);
       const m=Math.max(...perms.map(pi=>pi.reduce((s,j,i)=>s+h[i][j],0)));
       let w=0, D=0;
       for(const z of [x,y])for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)w+=val(z[i]-z[j],p);
       for(let q=p;q<=2*R;q*=p){
         const hist=new Map(); const mod=t=>(t%q+q)%q;
         for(const t of x)hist.set(mod(t),(hist.get(mod(t))||0)+1);
         for(const t of y)hist.set(mod(t),(hist.get(mod(t))||0)-1);
         for(const k of hist.values())D+=Math.abs(k)*(Math.abs(k)-1)/2;
       }
       if(v+D!==m+w||m>l+4*a0)throw new Error(JSON.stringify({x,y,p,v,D,m,w,l,a0}));
       if(a0>0&&v===w+l+4*a0&&!sharp)sharp={x,y,p,lam,mu,c0,a0,l,v,w,m};
       ++checks;
     }
   }
   bin.push(x);
 }
 return {R,pairs,checks,sharp,contentGcd,minC};
}
console.log([24,40,64].map(audit));
```

- [March tournament OCR variance decomposition](https://github.com/eliottcassidy2000/math/commit/9661b7a487cce8dc66480fce9e03414e9de5a8d4) suggested decomposing the observable before taking a bound. Here the signed class imbalance produces the exact difference between an optimum matching and the raw product.
- [July tournament delete-and-double collision law](https://github.com/eliottcassidy2000/math/commit/bf7b729e730d35100de08d77bf1061ceeb0cee63) suggested keeping the two collision families distinct until the local surplus is computed; the unlike-side and like-side pair counts here cancel to a binomial cost.
- [October modular-form prime-square congruences](https://github.com/eliottcassidy2000/math/commit/ca24324f176c11ee178a2c0709325394ebfe7a1e) suggested pushing the centered cubes to depth 27 before reading the coefficient content at depth 9. Reduction merely modulo 3 misses the sharp fixed factor.
- The seminar's root-free determinant and partial-cut tests suggested isolating a small invariant with its precise loss rather than requiring the entire local array to be random.

Next test: use \(M\), the internal Vandermonde product and the prime-depth defect to constrain packet counts; do not assume that the local maximizing matchings can be fixed globally across the primes.
