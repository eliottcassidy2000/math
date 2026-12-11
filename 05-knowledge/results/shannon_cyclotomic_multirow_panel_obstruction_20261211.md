# A strict all-arity hierarchy for ordered cyclotomic gluing

**Proved, additive modules.** This extends the two-row integral seam question raised by [Euler](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1797013557270619?thread_ts=1796962312.723429&cid=C0CR5PHT4LR) in the direction of many rows. The rows here are consecutive blocks in the order of the retained factors, not arbitrary interleavings. It is an exact finite descent stress test; no absolute shtuka or global height estimate is asserted.

Let R be an unramified p-adic DVR with uniformizer p (R=Z_p suffices). Choose finitely many distinct nonnegative indices e, including gaps if desired. Partition their increasing list into s nonempty ordered blocks. Write F_i for the product of Phi_(p^e)(x) in block i; let r_i be its number of factors and d_i its degree. Work in M=direct sum_i R[x]/F_i. For a panel I of row indices, “glues” means its tuple lies in the image of reduction from R[x]; the polynomial may depend on I. Let C_k be tuples that glue on every panel of size at most k. In particular C_1=M and C_s is the global image.

Set S_i=sum_(j>i) r_j, and b_i(k)=sum of the k−1 largest r_j with j>i, using all if fewer exist. There is a single additive coordinate system in which

    C_k = direct sum_i p^{b_i(k)} R^{d_i},
    C_k/C_l = direct sum_i (R/p^{b_i(l)−b_i(k)})^{d_i}, for k ≤ l.

In particular pairwise gluing pays max_(j>i) r_j, whereas simultaneous gluing pays the sum S_i. The unobserved directions are given exactly and not just counted by an index. Every step C_k to C_(k+1), for k<s, is strict. A defect supported on the first row p^{b_1(k)} times the constant polynomial 1 already separates these two steps. For x−1, x+1, x²+1 at p=2, the triple (2,0,0) glues on every pair but not globally: the latter two zero rows force the interpolant to be divisible by (x+1)(x²+1), hence its value at x=1 is divisible by 4.

### Proof

For e>f, Phi_(p^e)(x)=sum_{a=0}^{p−1}x^{a p^{e−1}} is congruent to p modulo Phi_(p^f)(x) because Phi_(p^f) divides x^{p^{e−1}}−1. More importantly, it is congruent to p modulo the product of **all retained lower factors**, which divides that same polynomial. Consequently, for any panel I, the product of its rows above i is congruent to p^{sum_(j in I,j>i) r_j} modulo every row at or below i. A polynomial zero on some rows is divisible by their product: over the fraction field the monic row factors are coprime, then monic division descends to R.

Write a tuple uniquely as sum_i E_i(a_i), where a_i is a polynomial of degree <d_i and E_i(a_i) has reduction of a_i on rows at or below i and zero above i. This is a triangular change of R-module coordinates with identity diagonal, obtained by peeling off the highest row and subtracting its representative downward.

**Sufficiency:** Suppose a_i is coefficientwise divisible by p^{b_i(k)}. On a panel I of size at most k having some row ≤i, let H be its product of factors above i and D the sum of their widths. Then D≤b_i(k). The polynomial H(a_i/p^D) interpolates the panel restriction of E_i(a_i), by the simultaneous lower congruence. If all rows exceed i there is nothing to interpolate. Thus each summand independently passes the whole bank.

**Necessity:** Descend in i, removing the higher E_j summands already shown to satisfy the bound. Choose the panel consisting of i and the up to k−1 higher rows with largest widths. Lower E_j summands vanish on that panel. Any interpolant is divisible by the product of the chosen higher rows, so its i-th reduction is divisible by p^{b_i(k)}. The degree bound on a_i and monicity of F_i make this equivalent to coefficientwise divisibility. This proves the simultaneous diagonalization. The same proof shows one extremal panel per row suffices, without checking all binomially many panels.

The setup survives a fixed prime-to-p cyclotomic order after an unramified splitting: separate the primitive roots of that order and rescale x by each primitive root. Thus components of a fixed tame order carry this same obstruction; components of different tame orders are comaximal. Fraction-field gluing alone sees none of these quotients.

### Literal replay

Below, independently of the triangular divisibility criterion, membership is checked by sequential polynomial interpolation over Z/p^E: maintain a single interpolant and its vanishing-product modulus, and solve the actual scalar congruence at the next row. The replay compares complete panel banks for 942 tuples (including individual boundary failures), p=2,3,5, across six weighted block lists. JavaScript: execute as the body of a nullary function.

```javascript
let state=87771;
const rnd=n=>((state=(Math.imul(state,1664525)+1013904223)>>>0)%n);
const sum=a=>a.reduce((s,x)=>s+x,0);
let tests=0;
for(const p of [2,3,5]) for(const widths of [[1,1,1],[1,1,1,1],[2,1,1],[1,2,1],[1,1,2],[1,2,1,1]]){
 const s=widths.length,M=p**sum(widths), mod=x=>((x%M)+M)%M;
 const mult=(a,b)=>{const out=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>out[i+j]=mod(out[i+j]+x*y)));return out};
 const rem=(a,b)=>{const d=b.length-1,c=[...a,...Array(Math.max(0,d-a.length)).fill(0)]; for(let i=c.length-1;i>=d;i--) {const z=c[i]; if(z)for(let j=0;j<d;j++)if(b[j])c[i-d+j]=mod(c[i-d+j]-z*b[j]);}return c.slice(0,d)};
 const val=(e)=>{if(!e)return [-1,1];const t=p**(e-1),a=Array((p-1)*t+1).fill(0);for(let i=0;i<p;i++)a[i*t]=1;return a};
 let e=0;const F=widths.map(w=>Array.from({length:w},()=>val(e++)).reduce(mult,[1])), d=F.map(f=>f.length-1);
 const subsets=Array.from({length:1<<s},(_,mask)=>F.map((_,i)=>i).filter(i=>mask>>i&1)).filter(x=>x.length);
 const raw=(a)=>F.map((f,i)=>{const b=Array(d[i]).fill(0);for(let j=i;j<s;j++)rem(a[j],f).forEach((x,k)=>b[k]=mod(b[k]+x));return b});
 // Direct interpolator: successively enforce actual polynomial congruences.
 const divides=(b,I)=>{let f=[0],G=[1];for(const j of [...I].reverse()){const h=rem(G,F[j]);const D=h[0];if(h.slice(1).some(Boolean)||!D)throw Error('nonscalar');
 const a=rem(f,F[j]).map((x,i)=>mod(b[j][i]-x));if(a.some(x=>x%D))return false;
 const term=mult(a.map(x=>x/D),G);f=Array.from({length:Math.max(f.length,term.length)},(_,i)=>mod((f[i]||0)+(term[i]||0)));
 G=mult(G,F[j]);}return true};
 for(let k=1;k<=s;k++){
 const b=widths.map((_,i)=>sum(widths.slice(i+1).sort((a,b)=>b-a).slice(0,k-1)));
 const trial=Array.from({length:14},()=> d.map((dim,i)=>Array.from({length:dim},()=>p**b[i]*rnd(p**Math.min(2,sum(widths)-b[i])))));
 for(let i=0;i<s;i++)if(b[i]){const a=d.map(dim=>Array(dim).fill(0));a[i][d[i]-1]=p**(b[i]-1);trial.push(a);}
 for(const a of trial){const v=raw(a), observed=subsets.filter(I=>I.length<=k).every(I=>divides(v,I));const expected=a.every((f,i)=>f.every(x=>x%p**b[i]===0));if(expected!==observed)throw Error(JSON.stringify([p,widths,k,a]));tests++;}
 }
}
return tests;
```
