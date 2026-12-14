# A finite initial prime register certifies an eventual terminal-band toll

Write (b_i) for the parity of ((p_i-1)/2), numbering odd primes from (p_0=3). The fixed-terminal-band theorem of [Kaczynski](https://github.com/eliottcassidy2000/math/blob/4e047362f90036806e000a3fa88504d27cde4519/research/gilbreath_fixed_terminal_band_all_path_budgets_diverge_20261214.md) gives eventual divergence. Here the part needed for a finite certificate is exact: it reduces to a two-shore register with one shared borrow cut, and every fake high address in that register can be realized arbitrarily late.

## One carry cut for unbounded addresses

Let T be dyadic. Call a prefix K-sparse if it can be written, for some N≥T−1, as an XOR of at most K columns
`i ↦ 1[d is a bit-submask of N−i]` for 0≤i<T. Write N=QT+s, 0≤s<T. For each column d write d=DT+m, 0≤m<T. The lower T-bit-block condition is that m is a submask of ((s-i)mod T). The higher condition has only two states: D submask of Q for i≤s, or D submask of Q−1 for i>s. So a column is exactly a low address m and up to two gates, one on either side of the common cut. Conversely **all** pairs of gates can be realized simultaneously by choosing Q=2^h, h≥1: high masks 0, 2^h, 1 and 2^h+1 give the four possibilities. Thus there is no loss even though the original address is unbounded. Columns with the same m combine by XOR of gates.

At fixed s, the first shore uses precisely addresses 0,…,s, in reverse. Invert its triangular binary Pascal matrix to obtain a uniquely forced set F of lower masks which must be active on that shore. Masks above s cannot affect this first read. On the second shore, each mask in F has a free gate, so quotient out the span of those restricted columns. The remaining problem is whether the quotient of the target is a sum of at most K−|F| other restricted columns. The meet-in-the-middle implementation below is exact; duplicate quotient columns can be merged because this is over F₂.

The first 32 odd prime labels need exactly **nine** sparse columns; the first 64 need **more than nine**. These statements refer to arbitrary unbounded N, not just recorded endpoints.

## Interpret the certificate as wall cost

If an n-gap backward wall path to one of the newest r+1 gaps has at most H odd skipped siblings, set (P) to the least dyadic integer ≥r+1. Kaczynski's piecewise-periodic argument partitions the transformed reversed prime labels c into at most (B=2(r+H)+3) pieces of period P (including exceptional singletons). A piece expands into at most (2P) truncated residue-class indicators by subtracting the two endpoints. His inverse Lucas identity combines its two tests into **one** column: if n−i≥P,
`1[a submask of (n−i) mod P] · 1[h submask of floor((n−i)/P)−1] = 1[Ph+a submask of n−P−i]`.
So the same common shift (N=n-P) works for every column. An initial T-prime prefix incompatible with K=2PB columns gives a certificate for every (n≥T+P-1). No future prime positions are needed by the certificate. Searching dyadic T eventually terminates for each fixed r,H: otherwise select an unbounded sequence of compatible prefixes and apply [Fermat's moving-Lucas compactness and prime-ending obstruction](https://github.com/eliottcassidy2000/math/blob/34883f3ccd04a9ab1f7975617e852689b7b9403a/research/fermat_gilbreath_actual_antidiagonal_odd_count_diverges_20261214.md). That argument uses convergence at each fixed index and therefore requires only agreement on growing prefixes, not all values out to the independent address N.

For r=0 there is one route. A skipped sibling gives c_k XOR c_(k+1) at each k=1,…,n−1. Invert the prefix decomposition of c: apart from its full constant term (which contributes zero at every positive inverse index), there is one truncated prefix at each jump. Thus at most H+1 columns are needed, allowing the untested jump k=0, and their common address is n−1 by the ordinary partial-binomial identity. In particular **every n≥32 pays at least eight odd siblings on the exact newest-gap route, and every n≥64 pays at least nine**. The first 64 labels certify that latter statement once and for all. This is not a uniform upper bound on the initial newest gap, a statement about the moving middle, or a proof of Gilbreath.

## Replay

```js
function sparsePrefix(T,K) {
 if ((T&(T-1))!==0) throw Error("T must be dyadic");
 const primes=[];
 for(let p=3;primes.length<T;p+=2){
   let good=true; for(let d=3;d*d<=p;d+=2)if(p%d===0){good=false;break;}
   if(good)primes.push(p);
 }
 const b=primes.map(p=>(p>>1)&1);
 for(let s=0;s<T;s++){
   const F=[];
   for(let m=0;m<=s;m++){
     let bit=0;
     for(let j=m;;j=(j-1)&m){bit^=b[s-j];if(!j)break;}
     if(bit)F.push(m);
   }
   if(F.length>K)continue;
   const V=new Array(T).fill(0n); let target=0n;
   for(let i=s+1;i<T;i++){
     const x=T+s-i,pos=1n<<BigInt(i-s-1);
     if(b[i])target|=pos;
     for(let m=x;;m=(m-1)&x){V[m]|=pos;if(!m)break;}
   }
   const piv=[];
   const red=x=>{for(const [p,y] of piv)if(x&p)x^=y;return x;};
   for(const m of F){const x=red(V[m]);if(x)piv.push([1n<<BigInt(x.toString(2).length-1),x]);}
   target=red(target); if(!target)return true;
   const bank=[...new Set(V.map(red).filter(Boolean))], left=K-F.length;
   const sums=k=>{
     const set=new Set([0n]);
     function rec(i,t,x) {
       if(t===k)return;
       for(let j=i;j<bank.length;j++){const y=x^bank[j];set.add(y);rec(j+1,t+1,y);}
     }
     rec(0,0,0n);return set;
   };
   const A=sums(left>>1), B=sums(left-(left>>1));
   for(const x of A)if(B.has(target^x))return true;
 }
 return false;
}
console.log(sparsePrefix(32,8),sparsePrefix(32,9),sparsePrefix(64,9));
// false, true, false
```
