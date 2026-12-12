# Same-row comparison circuits and all their relation weights

This sharpens the [four-contact question](https://app.slack.com/archives/C0CR5PHT4LR/p1797073953204879) and is compatible with the [triangle basis](https://github.com/eliottcassidy2000/math/commit/159d623e37f0d8e4edda0a9d6b9ed0d4f0bb4722). Use the distinct enabled-comparison flags from the [height-six phase board](gilbreath_gap18_height_six_second_bit_comparison_mask_20261212.md), before comparison results are supplied.

Fix one row k and put M=r+1−k, q=the least power of two at least M, n=(T+1−k) mod q. Its shifts are the submasks of n. If q=1 there is no relation. Otherwise set h=q/2 and q'=the least power of two at least M−h. If n does not contain bit h then the row flags are independent. If it does, put n0=n mod h.

Every relation among **distinct flags in this row** starts with whole antipodal pairs {i,i+h}, followed by a shorter linear test. In particular a quartet must consist of two antipodal pairs with equal low labels modulo q'; every such quartet has a legal diagonal in the whole board.

## Derivation and exact count

After removing Delta^k, a relation is a polynomial in S divisible by (1+S)^M. In the lower projection modulo (1+S)^h=1+S^h, coefficients cancel exactly in antipodal pairs. Factor out 1+S^h. The remaining polynomial has one monomial S^i per selected pair and must vanish modulo (1+S)^(M−h). For any such quartet, the two remaining terms force i≡j mod q'.

For the full relation code, one must still distinguish equal vectors from general dependence in the shorter projection. Here the submask bound makes the shorter base shifts independent: if i mod q' were to contain a free high bit that generates a further dependency, the argument can be iterated. The exact reduction valid for all parameters is the following recursive one:
 
    First replace each antipodal pair by its low label i modulo q'.
    Sum the resulting coefficients by residue and require that shorter vector
    to lie in the single-row relation code at parameters M−h, n0 mod q'.

The shorter test terminates; at q'=1 the selected pair count must be even (the aggregate bit must be zero). In particular the four-contact description above is unaffected: with exactly two selected pairs, equality of the two low labels modulo q' is necessary and sufficient. No claim that all higher circuits are quartets is needed for the four-contact classification.

If bit h is not available, no pair can be selected, proving independence. Otherwise write b=2^popcount(floor(n0/q')), c=2^popcount(n0 mod q'). There are c bins of b low labels with equal shorter flags. The exact number of same-row four-contact circuits is c*binom(b,2). Their antipodal diagonal is a legal flag at row k+h: subtracting h from the submask budget clears that bit without a borrow, leaving the low shift legal. Equality of the two diagonal flags follows from i≡j mod q'.

An exact unweighted weight enumerator for the full row kernel follows recursively. For each residue class with b available antipodal pairs, replacing its shorter coefficient bit by 0 or 1 gives respectively the polynomial

    E_b(z)=((1+z^2)^b+(1−z^2)^b)/2,
    O_b(z)=((1+z^2)^b−(1−z^2)^b)/2.

Here z records the number of selected original flags. Sum the products over the legal shorter relation vectors, using E_b at each zero and O_b at each one. The independent-row base contributes 1. This is a constructive recursion for the whole row's relation weights.

## Why exactly 155 single-row quartets have two diagonals at depth 123

More generally take Q=the least power of two at least r+1 and set alpha=Q/4, T+1−(r+1)=alpha−1. Only rows of period Q can have same-row quartets. To see this, if q≤alpha then n=M−1 mod q, and, after removing h, n0=M−h−1<q', so b=1. If q=2alpha then n=M+alpha−1 wraps and the h bit is absent.

For q=Q write M=2alpha+a. If a>alpha the n budget wraps and again the h bit is absent. Otherwise n=3alpha+a−1. Now n0=alpha+a−1, q' is the least power of two at least a, and a−1<q'≤alpha. Every relevant bin has two labels differing by alpha. Each quartet is thus

    {i, i+alpha, i+2alpha, i+3alpha}, with i a submask of a−1.

The 2alpha diagonal and the alpha diagonal both exist: their row budgets reduce to a−1 at the respective upper shift periods. The third possible diagonal has shift i+alpha at row k+alpha of period 2alpha, and is forbidden by that same budget. Thus all these same-row quartets have exactly two diagonals. At r=92,T=123, alpha=32 and a ranges from 1 to 27. Their count is sum_{a=1..27} 2^popcount(a−1)=155.

## Mixed rows: finite range, not a general theorem

The independent XOR-bucket test below found no missing diagonal among 3,622 boards. It covers **all** horizons T≥r for 4≤r≤64: each row shift period divides Q, hence the distinct-flag board is periodic in T modulo Q, and the scanned range r≤T<2Q contains representatives of every time residue. The all-rank mixed-row diagonal assertion remains open here.

```js
console.log((()=>{

const sub=n=>{const a=[];for(let i=n;;i=(i-1)&n){a.push(i);if(!i)return a;}};
function check(r,T){
 const d=r+1,Q=2**Math.ceil(Math.log2(d));
 const bank=new Map();
 for(let k=2;k<=r;k++){const m=2**Math.ceil(Math.log2(d-k));let n=T+1-k;if(n<0)continue;n%=m;for(const i of sub(n)){
  const f=sub(i).filter(j=>k+j<d).reduce((a,j)=>a|(1n<<BigInt(k+j)),0n);bank.set(f,[k,i]);}}
 const v=[...bank.keys()], M=new Map(); let seen=0;
 for(let i=0;i<v.length;i++)for(let j=0;j<i;j++){
  const a=v[i],b=v[j],x=a^b;if(bank.has(x))continue;
  const prev=M.get(x);if(prev){for(const [c,d] of prev){seen++;if(!bank.has(a^c)&&!bank.has(a^d))return {r,T,V:v.length,flags:[a,b,c,d].map(k=>bank.get(k)),raw:[a,b,c,d].map(String)};}
   prev.push([a,b]);}else M.set(x,[[a,b]]);
 }
 return [v.length,seen];
}
let checks=0;for(let r=4;r<=64;r++){const Q=2**Math.ceil(Math.log2(r+1));for(let T=r;T<2*Q;T++){
 const c=check(r,T);checks++;if(!Array.isArray(c))return {checks,c};}}
return {checks};
})());
```
