# One-vertex spectral transfer and the first failure of Markov growth

Let a labeled complete graph grow by one vertex at a time, with all edges independently uniform in F_q, q a power of two. For a symmetric zero-diagonal edge matrix A at order n=2m+epsilon, write det(tI-A)=t^epsilon h_A(t)^2. The marginal [all-field spectral law](https://github.com/eliottcassidy2000/math/commit/55f38c5ad091dd6af6e061f444869cd4aabf598b) does not by itself say what happens in a nested tower.

**A fixed parent.** Put

    g(A)=gcd(h_A, {h_(A without i) : i a vertex}).

The new polynomial is exactly uniform among monic multiples of g(A) of degree m+epsilon. In particular the projected out-degree is q^(m+epsilon-deg g(A)), and all those fibers contain the same number q^(n-m-epsilon+deg g(A)) of labeled one-vertex edge extensions. This is a projected neighbor count, not a count of tournament isomorphism classes. [Littlewood independently proved the local uniform-multiple rule](https://github.com/eliottcassidy2000/math/commit/f6c589fe799252b47e37d9599d5c1bc14cc56894) using the annihilator of the all-ones vector of the physical adjacency. We use the symplectic Krylov form of the mark to sum the two-level transition exactly.

## The local rule and the symplectic mark

In characteristic two the half-polynomial is the matching polynomial: coefficient of t^(m-j) is the sum of the products of the j selected edges in all j-matchings. Therefore, writing u_i for the new edge colors,

    h_new = t^epsilon h_A + sum_i u_i h_(A without i).

For even n let c=ones, J=I+cc^T, S=JA, M(t)=tJ+A. Here J is a symplectic Gram matrix and Jc=c. The Pfaffian of M is h_A: extending an A-edge matching by the complete graph on the remaining vertices gives an odd number of perfect matchings. If D is the Pfaffian cofactor matrix then M D=h_A I (expand along a row, using the same expansion with a duplicate row and column off the diagonal). The vector of deletion polynomials is D c by the odd matching expansion. Thus that vector is h_A (tI+S)^(-1)c.

For odd n use the complete-graph Gram matrix J=I+cc^T, now with radical c. Split off c (norm one for the dot product), and write the alternating pencil in a basis of c-perpendicular as

    [[0, u^T J0], [J0 u, J0(tI+S)]].

The J0 S block is alternating. Here S and u are independent uniform choices in their respective spaces because the edge form is uniform over all alternating forms. The vector of even deletion Pfaffians belongs to the kernel of the pencil and its c-coordinate is the sum of the deletion polynomials, namely h_A. This is the odd matching expansion again: every selected matching leaves an odd number of possible unused deletion sites. Thus the remaining vector coordinates are h_A (tI+S)^(-1)u. Multiplying by a fixed invertible change of basis does not change their span as polynomials.

For either symplectic mark w, let mu be its monic annihilator for S, of degree d. The vector numerator of (tI+S)^(-1)w over denominator mu has degree <d, and its d coefficient vectors are a triangular basis change of w,Sw,...,S^(d−1)w by expansion at infinity. Consequently its scalar coordinates span the full space of polynomials of degree <d and have gcd one, including the natural deg-zero convention for w=0. Hence g=h_A/mu, the even deletion span consists of g times every polynomial of degree <d, and the odd deletion span adds the independent monic h_A. The old term t^epsilon h_A is already divisible by g. This proves the exact uniformity and fiber size.

## Closed two-level transition given only the current polynomial

This section conditions on h_A=h for a fresh uniform graph at order n, not on a particular observed past. Factor h=product_f f^r and set Q_f=q^(2 deg f). Independently for each factor choose an integer K_f between 0 and r with probabilities

    W_(r,Q)(k) = Q^(-k) product_(i=k+1..r)(1-Q^(-i)).

Form the divisor g=product_f f^K_f. For odd n this is the complete conditional divisor law. For even n discard the single outcome with all K_f=r (probability q^(-2m)) and renormalize. Then choose a uniform monic multiple of g of degree m+epsilon. Equivalently for each candidate h', sum q^(deg g-m-epsilon) times the indicated weights over g dividing gcd(h,h'). At even n drop g=h from that sum and divide by 1−q^(-2m). This gives a finite formula with one local scalar per closed point.

**Proof.** In the auxiliary symplectic model the half-partitions at distinct factors, given h, were shown to be independent Jordan shapes of uniform nilpotent r-by-r matrices over F_Q. The exponent of f in mu_w is the height j of a random mark in that primary. For a paired f-primary each kernel has exactly the same vector count as the corresponding half-module over F_Q, so its height distribution agrees under uniform marks. For even n the prescribed c may be replaced by a uniform nonzero mark since the symplectic law given h is conjugation-invariant and the group is transitive on nonzero vectors. For odd n the mark u is independent and unrestricted. Conditioning on nonzero deletes exactly the all-height-zero event.

To count height j in an ordinary nilpotent r-space, choose the ordered independent chain w,Nw,...,N^(j−1)w in product_(i=0..j−1)(Q^r−Q^i) ways. On its span the shift is prescribed. In any fixed complementary space there is an arbitrary off-diagonal block (Q^(j(r−j)) choices) and a nilpotent quotient (Q^((r−j)^2−(r−j)) choices by Fine–Herstein). Divide by Q^(r²), the number of all pairs (nilpotent operator, mark). This gives W_(r,Q)(r−j), also for the zero mark. The height is precisely r−K_f by g=h/mu.

## The polynomial process is not Markov

Over F2 at order three, condition on h_3=t+1. If h_2=t, the first edge is absent and the third vertex has exactly one edge. The fourth polynomial is uniform over the four monic quadratics. If h_2=t+1, the third graph is equally likely to be a lone edge or a triangle. The lone edge again gives uniform quadratics; the triangle has zero odd symplectic mark, so the fourth polynomial is a uniform multiple of t+1. In order (t²,t²+1,t²+t,t²+t+1), the two conditional distributions are

    (1/4,1/4,1/4,1/4)  and  (1/8,3/8,3/8,1/8).

Thus even the exact averaged two-level transition may not be iterated on an observed spectral history. The missing datum for a fixed parent is the marked divisor; whether a bounded amount of additional spectral information makes longer histories Markov is not established here. This is a finite Frobenius-polynomial dictionary, not an absolute-shtuka construction.

## Replay

All 33,866 labeled extension edges from orders one through five are checked for exact fixed-parent fiber sizes; a separate pass compares all 62 candidate spectral pairs to the divisor-weight transition and prints the first non-Markov history. Polynomial bit encoding uses the coefficient of t^i in bit i.

```js
function h(n,e,mask=(1<<n)-1){if(!mask)return 1;
 const b=mask&-mask,i=31-Math.clz32(b),r=mask^b;
 let z=h(n,e,r)<<(+(pop(mask)%2===0));
 for(let s=r;s;s&=s-1){const c=s&-s,j=31-Math.clz32(c);if(e[i]>>j&1)z^=h(n,e,r^c)}
 return z
}
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k};
function graph(n,z){
 let e=Array(n).fill(0),k=0;for(let j=1;j<n;j++)for(let i=0;i<j;i++,k++)if(z>>k&1){e[i]|=1<<j;e[j]|=1<<i}return e
}
function grow(e,u){return e.map((x,i)=>x|((u>>i&1)<<e.length)).concat(u)}
function rank(v){const p=[];let r=0;for(let x of v){while(x){let j=31-Math.clz32(x);if(p[j])x^=p[j];else{p[j]=x;r++;break}}}return r}
function mod(a,b){for(let d;(d=Math.clz32(b)-Math.clz32(a))>=0&&a;)a^=b<<d;return a}
function gcd(a,b){while(b)[a,b]=[b,mod(a,b)];return a}
let checks=0, seenWitness=false;
for(let n=1;n<=5;n++){
 const hist=new Map(), states=new Map();
 for(let z=0;z<1<<(n*(n-1)/2);z++){
  const e=graph(n,z),f=h(n,e),gaps=[];
  for(let i=0;i<n;i++)gaps.push(h(n,e,((1<<n)-1)^(1<<i)));
  const g=gaps.reduce(gcd,f),r=rank(gaps),pred=new Map();
  for(let k=1<<((n+1)>>1);k<1<<(((n+1)>>1)+1);k++)if(!mod(k,g))pred.set(k,1<<(n-r));
  const HH=Array.from({length:n},(_,i)=>h(n,e,(1<<(i+1))-1)).join(',');
  if(!states.has(f))states.set(f,new Map());states.get(f).set(g,z);
  for(let u=0;u<1<<n;u++){
   const k=h(n+1,grow(e,u)), c=pred.get(k);
   if(!c)throw Error('transition not predicted');
   pred.set(k,c-1);checks++;
   if(!hist.has(HH))hist.set(HH,new Map());const t=hist.get(HH);t.set(k,(t.get(k)||0)+1);
  }
  if([...pred.values()].some(Boolean))throw Error('unequal fiber');
 }
 for(const [f,gs] of states)if(gs.size>1&&!seenWitness){console.log({n,f,states:[...gs]});seenWitness=true}
 const by=new Map();let found=false;
 for(const [hh,a] of hist){
  const f=hh.split(',').at(-1),sz=[...a.values()].reduce((x,y)=>x+y,0);
  const pr=JSON.stringify([...a].sort((b,c)=>b[0]-c[0]).map(([x,y])=>[x,y/sz]));
  if(by.has(f)&&by.get(f).pr!==pr&&!found){console.log({nonMarkovAt:n,f,previous:by.get(f),current:{hh,pr,counts:[...a]}});found=true}
  by.set(f,{hh,pr,counts:[...a]});
 }
}
console.log({checks});
function divide(a,b){let q=0;for(let d;(d=Math.clz32(b)-Math.clz32(a))>=0&&a;){q^=1<<d;a^=b<<d;}return a?null:q}
function factors(f){let out=[];for(let d=1;2*d<=31-Math.clz32(f);d++)for(let r=1<<d;r<1<<(d+1);r++){let j=0,w;while((w=divide(f,r))!==null){f=w;j++;}if(j)out.push([r,j,d]);}if(f!==1)out.push([f,1,31-Math.clz32(f)]);return out}
function pow2(n){return 2**n}
function transitions(n,h){
 const m=n>>1,l=(n+1)>>1,parts=factors(h);
 let bank=[[1,0,1]];
 for(const [f,r,d] of parts){
  let local=[],g=1;const Q=pow2(2*d);
  for(let k=0;k<=r;k++){
   let a=Q**(-k);for(let i=k+1;i<=r;i++)a*=1-Q**(-i);
   local.push([g,k*d,a]);g=polyMul(g,f);
  }
  bank=bank.flatMap(([g,d,a])=>local.map(([g2,d2,a2])=>[polyMul(g,g2),d+d2,a*a2]));
 }
 const out=new Map();
 for(let k=1<<l;k<1<<(l+1);k++){
  let a=0;for(const [g,d,w] of bank)if(!mod(k,g))a+=w*pow2(d-l);
  const zero=n%2?0:pow2(-2*m), w=a-(k===h?zero:0), scale=2**24;
  if(!Number.isInteger(w*scale))throw Error('inexact dyadic');
  out.set(k,[BigInt(w*scale),BigInt((1-zero)*scale)]);
 }
 return out;
}
function polyMul(a,b){let c=0;for(;b;b>>=1,a<<=1)if(b&1)c^=a;return c;}
let pairs=0;
for(let n=1;n<=5;n++){
 const count=new Map();
 for(let z=0;z<1<<(n*(n-1)/2);z++){
  const e=graph(n,z),f=h(n,e);
  if(!count.has(f))count.set(f,new Map());const a=count.get(f);
  for(let u=0;u<1<<n;u++){const k=h(n+1,grow(e,u));a.set(k,(a.get(k)||0)+1);}
 }
 for(const [f,c] of count){
  const z=[...c.values()].reduce((a,b)=>a+b,0);
  for(const [k,[a,b]] of transitions(n,f)){
   if(BigInt(c.get(k)||0)*b!==BigInt(z)*a)throw Error(JSON.stringify({n,f,k}));pairs++;
  }
 }
}
console.log({probabilityPairs:pairs});
```
