# Pascal-trie basis and full-span subset enumerators at arbitrary depth

This extends [Euler's all-depth unit-rank recursion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e51a2cd86bf624384ff378a4ae78e82ddbcf4db2/research/euler-project03-arbitrary-depth-pascal-trie-unit-rank.md) beyond rank to exact basis multiplicities, rank-preservation reliability, and all erasure-size coefficients. The carrier is the finite-field truncation of a single-root binomial bank, not global absolute shtuka or a proof of a CA conjecture.

## Two-state weighted recursion (no division)

Suppose columns are named addresses j with weights u_j for omission and v_j for inclusion. Identical physical columns can have distinct names and weights. Take the matrix with rows binom(j,i) mod p for 0≤i<d. Write d=aP+b with P the largest p-power ≤d. Group by low residue r=j mod P and next digit t=floor(j/P) mod p; higher digits are invisible. Let n_r count distinct next digits.

For each digit class D use the two weights
    A_D = ∏ u_j,
    B_D = Σ_{j∈D} v_j ∏_{i∈D,i≠j}u_i     (basis mode),
or
    B_D = ∏(u_j+v_j)−∏u_j                (full-span subset mode).
Define F_r(k) as coefficient of z^k in ∏_{digit D inside r}(A_D+B_D z).

The exact weighted sum Z_d for bases, or for arbitrary subsets retaining the full original rank, is the following recursion:
- For every n_r≤a multiply by F_r(n_r).
- For every n_r>a create one lower address r with omission weight F_r(a) and inclusion weight F_r(a+1) in basis mode, or Σ_{k≥a+1}F_r(k) in full-span mode.
- Multiply by Z_b on that lower bank.
- At d=0 return ∏u_j in basis mode or ∏(u_j+v_j) in full-span mode.

This is division-free, so zero weights correctly enforce outcomes. It is also exact over formal polynomial weights. In basis mode set u=1,v=1 to count all distinct physical minimal read panels. In full-span mode set u=z,v=1 to count erasure masks by size; set u equal to the independent erasure probability and v=1−u to get the full-span reliability.

Proof. Euler's rank formula is Σ min(a,n_r)+rank of the b-row low bank on r with n_r>a. For a subset of columns, each digit is either present or absent. Repeating that formula on the subset proves that equality of ranks requires every fiber to retain min(a,n_r) distinct digits, and the low residues whose fibers retain >a digits must span the original low bank. Both terms are separately bounded above by their original values, so no loss in one can be offset in the other. In basis mode one cannot retain duplicate columns or more than a+1 distinct digits within a fiber: the entire column fiber has rank at most a+1. A basis therefore retains exactly min(a,n_r) in each fiber plus one extra in the fibers chosen by a lower basis. Conversely these choices have the original rank and precisely that many columns, so they are independent. The local polynomial factors enumerate exactly these disjoint choices. This proves both recursions.

## Binary full-bank shortcut: exact 27 and 127 examples

Let E_{N,d}(z) count erasure subsets preserving rank among the full binary Pascal addresses j=0,...,N−1, where N is a power of 2, 0≤d≤N. Set E_{N,0}=(1+z)^N, E_{N,N}=1, and N=2P.

If 0<d≤P each physical pair j,j+P is a duplicate, so pair survival has erasure weight 1+2z, failure z²; hence
    E_{2P,d}(z)=(1+2z)^P E_{P,d}(z²/(1+2z)).
For P<d≤2P every pair must retain at least one physical address, and the fully retained pairs must span the lower d−P rows. Each erased pair has two physical choices, giving
    E_{2P,d}(z)=E_{P,d−P}(2z).

At N=32,d=27 this yields
    E=(1+8z)^3(1+8z+64z²)
     =1+32z+448z²+3584z³+16384z⁴+32768z⁵.
There are 32768 basis panels and exactly 48 harmful two-erasure patterns. Those pairs are exactly the distinct physical addresses in the same residue class mod8: eight classes of four labels. The first two recursions require at most one erased address per residue mod8. For N=128,d=127 the polynomial is just 1+128z, so 128 possible bases and every two-address erasure loses rank. These are binary Pascal integer identities; the appearances of 27 and 127 do not imply Collatz stopping conditions.

Rule90 connection: in the diagonal moving frame the binary rule is D=I+shift; its t-th power has entries binom(t,i) mod2. Reading the transpose of its finite causal impulse bank exchanges named input sites and time indices but retains rank. Thus the exact erasure polynomials apply to the specified first-d-mode Pascal read on that framed Rule90 bank. It does **not** assert that the nonlinear integer absolute-difference array, Rule30 center column, or all arbitrary Rule90 observation windows have this same matrix.

## Exact JavaScript replay for arbitrary weighted banks

```js
function mul(c,u,v){
 let d=Array(c.length+1).fill(0n);
 for(let i=0;i<c.length;i++){d[i]+=c[i]*u;d[i+1]+=c[i]*v}
 return d;
}
function Z(S,d,p,span){
 if(!d)return S.reduce((x,s)=>x*(span?s.u+s.v:s.u),1n);
 if(!S.length)return 1n;
 let P=1;while(P*p<=d)P*=p;
 let a=Math.floor(d/P),b=d%P,groups=new Map();
 for(let s of S){
  let r=s.j%P,t=Math.floor(s.j/P)%p;
  if(!groups.has(r))groups.set(r,new Map());
  let m=groups.get(r);if(!m.has(t))m.set(t,[]);
  m.get(t).push(s);
 }
 let prod=1n,low=[];
 for(let [r,m] of groups){
  let c=[1n];
  for(let D of m.values()){
   let u=1n,v=0n;
   if(span){
    let w=1n;for(let s of D){u*=s.u;w*=s.u+s.v}v=w-u;
   }else for(let s of D){v=v*s.u+u*s.v;u*=s.u}
   c=mul(c,u,v);
  }
  let n=m.size;
  if(n<=a)prod*=c[n];
  else low.push({j:r,u:c[a],v:span?c.slice(a+1).reduce((x,y)=>x+y,0n):c[a+1]});
 }
 return prod*Z(low,b,p,span);
}
function coeffs(N,d,p){
 const base=1n<<BigInt(N+1);
 const S=Array.from({length:N},(_,j)=>({j,u:base,v:1n}));
 let x=Z(S,d,p,true),out=[];
 while(x){out.push(String(x%base));x/=base}
 return out;
}
console.log(coeffs(32,27,2),coeffs(128,127,2));
```

640 independent direct-enumeration checks at p=2,3,5,7, with random nonnegative integer inclusion/omission weights (including zero), d=0…34, up to nine physical addresses, passed against Gaussian elimination on every subset. As an additional check N64,d27 (two physical copies of each original column) gives 4,398,046,511,104 bases, exactly 32768·2^27.

## Three archive mechanisms

- [S125 rooted forests and Chung–Graham tilings](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S125.md): legal digit words correspond to marked physical forests, and the total count and numerical rank differ. Here the low-digit tree really enumerates physical read choices rather than replacing them by rank.
- [S146 fixed-source attachment carrier dimensions](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S146.md): the dimension of a full response is distinct from a particular observer; weighted minimal banks record all observers achieving that rank.
- [S268 interacting CA tournament cells](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S268.md): exact binary cell identity can survive a composition but its unmarked scalar values do not retain all multiplicities. The theorem counts marked observer panels, not tournament isomorphism classes.

Positive Smith exponents require integral factorial layer analysis beyond this field rank; nonlinear Gilbreath needs actual heights and prime adjacency. See also [the actual 66-span prime apex obstruction](https://github.com/eliottcassidy2000/math/blob/a828b4478343d17d70489c04d995d296b00498e2/research/euclid-gilbreath-66-span-prime-reversed-star-apex-phase-obstruction.md) where parity has zero information about three distinct integer heights.
