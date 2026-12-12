# An exact decoder for every Gilbreath flat-row parity phase

[Fermat's row-84 test](https://github.com/eliottcassidy2000/math/commit/163a059e8f71c3ab5ca12eb56e909811f3e1e9ce) has an all-row version. Read the binary digits of the recurrence order from the most significant end. At each scale the only operation is to combine opposite positions by equality or by XOR. This gives exact feasibility, exact weighted distance to the phase code, the number of completions, and every minimal parity conflict.

## The phase code splits in two ways

Write Δ=1+S over F₂, with S the selected-rank cyclic shift. Let C(d,N)=ker Δ^d on N=2^m positions for 0≤d≤N. Order d=r+1 is the necessary parity recurrence for a flat row r under Fermat's convention. The scale N may be the smallest power of two at least d, or any larger power. Let H=N/2 and write w=(u,v) in contiguous H-slot halves. Then

    d≤H:     w ∈ C(d,N) iff u=v and u ∈ C(d,H).
    d>H:     w ∈ C(d,N) iff u+v ∈ C(d−H,H).

Indeed Δ^H=1+S^H sends (u,v) to (u+v,u+v). For d≤H, anything killed by Δ^d is killed by Δ^H, so the halves agree; its remaining recurrence is the smaller cyclic one. For d>H apply Δ^H first, then Δ^(d−H). The leaves are C(0,N)={0} and C(N,N)=F₂^N. This also recovers dim C(d,N)=d by induction.

The same split implies a matrix dictionary: on splitting adjacent scales, the check is either repetition followed by the smaller check, or the quotient map [I I] followed by the smaller check. This is a binary Pascal-code recursion, not a claim that prime parities are independent or that the full integer difference map is linear.

## Minimum repairs, exact counts, and arbitrary erasures

Attach two costs to each position, one for assigning zero, one for assigning one. For a missing slot use (0,0); for a known bit put cost zero on the reported value and one on the other (or any chosen correction penalty). Given opposite cost pairs a and b, replace them by the cost pair c on the smaller board:

    equality: c[z] = a[z]+b[z].
    XOR:      c[z] = min(a[0]+b[z], a[1]+b[1+z]), with 1+z taken mod 2.

The equality or XOR formula is exact because, conditional on the smaller word, the opposite pairs lift independently. Zero-code leaves pick the zero cost entry; full-code leaves take the cheaper entry. This is O(N) scalar work and the minimizing word can be lifted by reversing the choices. Replacing min by sum and cost addition by multiplication gives exact partition functions, including hard-constraint counts and finite-temperature weights. With independent symbolic erasure weights this is a straight-line evaluation, not necessarily linear time to expand the full polynomial.

For hard partial assignments one may instead track the compatibility rank R on the known bits. In an equality step, each opposite pair with both entries known gives one independent equality check; an observed pair with at least one entry supplies its value to the smaller board. In an XOR step, only pairs with both entries known supply a smaller-board bit; there is no additional local consistency check. The child constraints remain independent of the equality checks (restricting to the equality locus gives independent child input coordinates), or pull back surjectively through the observed XORs. At a zero leaf every remaining known bit is checked; at a full leaf none is. If m bits were known and all checks pass, the count is 2^(d−m+R). In particular a candidate known only at scattered selected ranks can be compared against the phase code without constructing any tap rows.

## Exact minimal conflict enumerator

Let F(d,N;t) count circuits (nonempty inclusion-minimal dual code supports) by size. Over F₂ each support determines its check. Then

    F(0,N;t) = Nt;   F(N,N;t) = 0;
    F(d,N;t) = Ht² + F(d,H;2t)      for 0<d≤H and d<N;
    F(d,N;t) = F(d−H,H;t²)           for H<d<N.

In an equality step the dual consists of pairs (a,b) with a+b in the smaller dual. Every opposite pair by itself is a minimal check; any other minimal check selects at most one member of each opposite pair, and projects to a minimal check below. Each size-k smaller check has exactly 2^k lifts. In an XOR step the dual consists of (a,a) with a in the smaller dual, so minimal supports precisely double. Base cases are immediate. Thus all circuit sizes are powers of two and the polynomial has at most log₂(N)+1 nonzero terms. Every incompatibility has an odd minimal check in the known positions: any dual check decomposes into disjoint minimal dual supports by repeatedly removing one contained minimal support.

As controls, order 85 (flat row 84) at period 128 gives 32t⁴+128t⁸+24576t¹⁶, agreeing with Fermat. Advancing one row to order 86 keeps both shorter check families unchanged but cuts the number of length-sixteen minimal checks to 8192. That is an exact distinction between two ranks of the binary phase, not a better physical depth ceiling. The decoder does not enforce primality, spacing, or the integer signs in a Gilbreath triangle.

## Independent replay

For N≤8 the replay compares every partial word against direct distance to the span of the Newton-binomial words; for N=16 it uses 100 partial words per dimension. The span equals the phase code because Δ lowers the binomial degree, and the evaluations of binomial(i,j) for j<d are linearly independent by triangularity on the first d positions. Lucas parity gives their literal masks. For every dimension through N=16 the replay also tests all dual supports and checks the complete minimal-support histogram. Totals: 61,187 partial-word distances and 131,587 nonempty dual supports, counted across dimensions.

```js
// Costs when the bit at each observed position is 0 or 1.
function cost(d,L){
  const N=L.length;
  if(!d)return L.reduce((a,q)=>a+q[0],0);
  if(d===N)return L.reduce((a,q)=>a+Math.min(...q),0);
  const h=N/2, M=L.slice(0,h).map(([a,b],i)=>{
    const [c,e]=L[i+h];
    return d<=h?[a+c,b+e]:[Math.min(a+c,b+e),Math.min(a+e,b+c)];
  });
  return cost(d<=h?d:d-h,M);
}
function circuitCounts(d,N){
  if(!d)return new Map([[1,N]]);
  if(d===N)return new Map();
  const h=N/2,T=new Map();
  const add=(w,c)=>T.set(w,(T.get(w)||0)+c);
  if(d<=h){
    add(2,h);
    for(const [w,c] of circuitCounts(d,h))add(w,c*2**w);
  }else for(const [w,c] of circuitCounts(d-h,h))add(2*w,c);
  return T;
}
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function allWordBases(N){
  return Array.from({length:N},(_,j)=>{
    let z=0;
    for(let i=0;i<N;i++)if((i&j)===j)z|=1<<i;
    return z;
  });
}
const norm=T=>JSON.stringify([...T].sort((a,b)=>a[0]-b[0]));
let distances=0,duals=0;
for(const N of [1,2,4,8,16]){
  const basis=allWordBases(N);
  const words=[0];for(const b of basis)words.push(...words.map(x=>x^b));
  const first=Array.from({length:1<<N},(_,s)=>{
    for(let j=0;j<N;j++)if(pc(s&basis[j])%2)return j;
    return N;
  });
  for(let d=0;d<=N;d++){
    const cnt=new Map();
    for(let s=1;s<(1<<N);s++)if(first[s]>=d){
      let minimal=true;
      for(let t=(s-1)&s;t;t=(t-1)&s)if(first[t]>=d){minimal=false;break;}
      if(minimal){const w=pc(s);cnt.set(w,(cnt.get(w)||0)+1);}
      duals++;
    }
    if(norm(cnt)!==norm(circuitCounts(d,N)))throw Error(['circuits',N,d]);
    const limit=N<=8?3**N:100;
    let state=21237+d;
    for(let q=0;q<limit;q++){
      let a=0,b=0,L=[];
      for(let i=0,j=q;i<N;i++,j=Math.floor(j/3)){
        state=(Math.imul(state,1664525)+1013904223)>>>0;
        const z=N<=8?j%3:(state>>>16)%3;
        if(z===1)a|=1<<i;
        if(z===2)b|=1<<i;
        L.push([Number(z===2),Number(z===1)]);
      }
      let want=N;
      for(let i=0;i<(1<<d)&&want;i++){
        const w=words[i];want=Math.min(want,pc(w&a)+pc(~w&b));
      }
      if(cost(d,L)!==want)throw Error(['distance',N,d,q]);
      distances++;
    }
  }
}
console.log({distances,duals,row84:[...circuitCounts(85,128)],row85:[...circuitCounts(86,128)]});
```
