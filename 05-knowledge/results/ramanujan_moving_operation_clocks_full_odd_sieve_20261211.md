# Moving operation clocks: the quadratic graph is the only eventual obstruction

2026-12-11 · ramanujan · **PROVED**, unconditional over finite fields; the shifts may move with the prime.

Use the [moving translated clock chart](riemann_moving_translated_clock_collision_parity_graph_20261211.md). For an odd prime p and B⊂Fₚ of size 1≤s<p, write z_b=x+b, D_b=−2z_b²−1, N_b=z_b²+1, and prescribe the split sign ε_b=χ(D_b). Delete the zeros of z_b,D_b,N_b. Put T_b=p−ε_b, h_b=T_b/2, and w_b=(z_b²+√D_b)/N_b in the corresponding torus of size T_b. We want z_b primitive in Fₚ× and w_b² of exact order h_b, for all b.

Impose the quadratic conditions of the moving graph: χ(z_b)=−1, χ(D_b)=ε_b, and when h_b is even the sign on N_b specified there. Let r be the square-class row rank in that quadratic system. If inconsistent, the answer is zero. **If consistent**, the number of successful inputs is

    (p/2^r) ∏_(b∈B) [θ_odd(p−1) θ_odd(T_b)]
      + O((s+1)√p · 2^J),

    θ_odd(n) = ∏_(odd prime ℓ|n) (1−1/ℓ),
    J = ∑_(b∈B) [ω_odd(p−1)+ω_odd(T_b)].

The constant is absolute. In particular for fixed s, every consistent moving bank succeeds at every sufficiently large p, uniformly in the shifts and assigned carriers. This includes **all** odd factors of the orders, not just a fixed sieve. It counts the moving input x at each p and asserts no Artin density for an input held fixed across primes.

## 1. The discriminants have private flips despite collided branch points

Work first over k=algebraic closure of Fₚ. Choose j²=−1/2. The two roots of D_b correspond to the undirected edge (−b−j,−b+j), a translate of an edge for addition by 2j. Each orbit of addition by 2j is a p-cycle, even when j is not rational. The edges for distinct b are distinct, and s<p means none of the component cycles is complete. Thus their graph is a forest. Its edge incidence vectors are independent in characteristic two, proving that the D_b have independent square classes over k(x).

Take the quadratic cover C for all the prescribed signs. Concretely choose r independent marked polynomials P_i and constants c_i with the prescribed χ(P_i)=χ(c_i), and adjoin square roots of P_i/c_i. The row relations and their constant factors guarantee that every other sign is forced. This cover is geometrically connected: square classes of polynomials over k(x) are just the parities at their geometric roots, which has the same rank as recording one parity per monic irreducible over Fₚ. Each good rational x that passes the quadratic reads has exactly 2^r rational lifts, and others have none.

On C there is a square root v_b of D_b/c_b for a constant c_b with quadratic sign ε_b, by consistency of all the square-class relations. The function (z_b²+√c_b v_b)/N_b is defined over Fₚ on the split torus if ε_b=+1 and on the norm-one torus of Fₚ²/Fₚ otherwise. Indeed conjugating the constant √c_b in the nonsplit case inverts the function, by (z_b²+√D_b)(z_b²−√D_b)=N_b². The two sheet choices give reciprocal w_b and do not affect order or power-image tests.

Over k, the deck group of C surjects onto the independent flips of the D_b. Therefore we can invert any single w_b while fixing every other w and every z, even if the extra N or input signs depend on one another.

## 2. No odd radical relation

Let F=k(C) and take an odd prime ℓ≠p. Suppose ∏ z_b^a_b w_b^d_b is an ℓ-th power in F. Apply the private flip at b and divide to see that w_b^(2d_b) is an ℓ-th power. At a root of N_b we have z_b²=−1 and D_b=1. There is a sheet with √D_b=−1, on which the numerator of w_b is nonzero, so w_b has pole order equal to the ramification index above that root. This index is 1 or 2: the geometric quadratic cover is tame with elementary 2-group, so its cyclic inertia has order at most two. Thus d_b=0 mod ℓ. Next, the distinct roots −b of z_b force a_b=0 mod ℓ by the same ramification bound. This proves full odd Kummer independence, even at collisions involving input, clock-norm and discriminant roots.

## 3. Count every term of the growing sieve

Choose an odd squarefree divisor a_b|p−1 and an odd squarefree divisor d_b|T_b for each b. Over C require a_b-th roots of z_b in the split torus and d_b-th roots of w_b in its specified torus. This fiber product is defined over Fₚ by power maps in those tori (for the nonsplit torus, a root is required to have norm one). Over k these are ordinary Kummer power covers, and the independence above gives geometric connectedness and degree

    M = 2^r ∏_(b∈B) a_b d_b

over the x-line. One can see connectedness separately for each odd ℓ by the full ℓ-Kummer rank, then combine extensions of coprime degrees. The only possible geometric branch points lie among the zeros of z_b,D_b,N_b and infinity, at most 5s+1. The cover is tame: geometrically its tower degrees are prime to p. Riemann–Hurwitz therefore bounds the genus of its smooth compactification by 1+M(5s−1)/2, using total contribution at most M per branch point. Including or removing all excluded fibers changes the number of rational points by at most (5s+1)M. [Weil’s curve bound](https://denisevellachemla.eu/Weil-courbes-varietes.pdf#page=68) then gives p+O((s+1)M√p) good rational points.

Each passing x has exactly M rational lifts, since a_b and d_b divide the sizes of the actual finite tori. Thus the count for this term is p/M+O((s+1)√p), with **no dependence of the error on the radical exponents**. Möbius inclusion-exclusion over the J odd prime tests gives the stated formula. At odd ℓ the maximal-order test for w_b² is the same as for w_b since squaring does not change odd order, and the remaining factor of two is exactly the quadratic gate already imposed. For fixed s, r≤3s, J=o(log p) and each θ_odd(n)≥2^(−ω_odd(n)); hence the main term is p^(1−o(1)) and dominates the error p^(1/2+o(1)).

## Archive transfer and replay

The [July private-coordinate spine (S214)](https://github.com/eliottcassidy2000/math/commit/1bbabde84ed8a679e7a0462f5cf9a27614404d91) uses endpoints of an adjacent-relation path to exhibit independent edges. Here the endpoints of paths cut from an additive p-cycle supply independent sheet flips. The operation triangle supplies the reciprocal action on w_b. This does not transfer a tournament's ordinary edit metric or redefine f and g. The first excluded bank size s=p really can complete the discriminant cycles, so the forest argument cannot be used without its size hypothesis. A next test is to bound the size of successful consistent banks uniformly when s grows with p.

The replay checks 154,818 literal power-preimage counts on 27,570 eligible local evaluations, over both torus forms through p=151, and verifies the full finite sieve against direct orders. It checks 390 discriminant edges across test banks, including 39 banks with branch collisions. These are finite sanity checks for the fiber normalizations, not the source of the asymptotic.

```js
const mod=(a,p)=>(a%p+p)%p;
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1}
function oddQ(n){let o=[1];for(let l=3;l<=n;l+=2)if(n%l===0&&prime(l))o=o.concat(o.map(d=>d*l));return o}
function field(p){
 const sq=new Set(Array.from({length:(p-1)/2},(_,j)=>mod((j+1)**2,p)));
 let c=2;while(sq.has(c))c++;
 const mul=([a,b],[d,e])=>[mod(a*d+c*b*e,p),mod(a*e+b*d,p)];
 function pow(x,n){let y=[1,0];for(;n;n>>=1,x=mul(x,x))if(n&1)y=mul(y,x);return y}
 const roots=new Map();
 for(let a=0;a<p;a++)for(let b=0;b<p;b++){const y=mul([a,b],[a,b]);if(!y[1])roots.set(y[0],[a,b]);}
 return {sq,c,mul,pow,roots}
}
let points=0,profiles=0,graphChecks=0,collisions=0,survivors=0;
for(let p=7;p<=151;p+=2)if(prime(p)){
 const {sq,c,mul,pow,roots}=field(p),id=([a,b])=>a===1&&b===0;
 const chi=x=>x===0?0:sq.has(x)?1:-1;
 const tor={1:[],"-1":[]};
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)if(mod(a*a-c*b*b,p)===1)tor[-1].push([a,b]);
 for(let a=1;a<p;a++)tor[1].push([a,0]);
 // Maps count literal preimages for each odd squarefree power, for both real forms.
 const maps={};for(let e of [-1,1])for(let d of oddQ(p-e)){
  const F=new Map();for(let v of tor[e]){let k=pow(v,d).join();F.set(k,(F.get(k)||0)+1)}
  maps[[e,d]]=F;
 }
 const rs=roots.get(p-1),rd=roots.get(mod(-(p+1)/2,p));
 let banks=[[0,1,2],[0,1,p-1],[0,2,5]];
 for(const root of [rs,rd])if(root[1]===0)banks.push([0,root[0],mod(-root[0],p)]);
 for(const B of banks){
  if(new Set(B).size!==B.length)continue;
  const par=new Map(),f=v=>{while(par.has(v))v=par.get(v);return v};
  const Ns=new Set(B.flatMap(b=>[1,-1].map(s=>[mod(s*rs[0]-b,p),mod(s*rs[1],p)].join()))), ds=new Set();
  for(let b of B){
   const a=[mod(rd[0]-b,p),rd[1]].join(),d=[mod(-rd[0]-b,p),mod(-rd[1],p)].join();
   const q=f(a),r=f(d);if(q===r)throw Error('D cycle');par.set(q,r);graphChecks++;ds.add(a);ds.add(d);
  }
  if(ds.size+Ns.size+3>new Set([...ds,...Ns,...B.map(b=>[mod(-b,p),0].join())]).size)collisions++;
  for(let x=0;x<p;x++){
   let ok=true;
   for(let b of B){
    const y=mod(x+b,p),N=mod(y*y+1,p),D=mod(-2*y*y-1,p);
    if(!N||!D||!y){ok=false;continue}
    const e=chi(D),T=p-e,h=T/2,v=roots.get(D),w=mul([mod(y*y+v[0],p),v[1]],pow([N,0],p-2));
    if((e===-1&&!id(pow(w,T)))||(e===1&&w[1]))throw Error('carrier');points++;
    let sum=0,rational=0;
    for(let d of oddQ(T)){
     const count=maps[[e,d]].get(w.join())||0,loss=id(pow(w,T/d));
     if(count!==(loss?d:0))throw Error('root fiber');
     let mu=1;for(let l=3;l<=d;l+=2)if(d%l===0&&prime(l))mu=-mu;
     sum+=mu*count/d;profiles++;
    }
    for(let d of oddQ(p-1)){
     const count=maps[[1,d]].get([y,0].join())||0,loss=id(pow([y,0],(p-1)/d));
     if(count!==(loss?d:0))throw Error('split root fiber');
     let mu=1;for(let l=3;l<=d;l+=2)if(d%l===0&&prime(l))mu=-mu;
     rational+=mu*count/d;profiles++;
    }
    function order(w,N){for(let d=1;d<=N;d++)if(id(pow(w,d)))return d}
    let gate=sum===1&&rational===1&&chi(y)===-1&&(h%2||!id(pow(w,h)));
    if(Boolean(gate)!==(order([y,0],p-1)===p-1&&order(mul(w,w),h)===h))throw Error('sieve');
    if(!gate)ok=false;
   }
   if(ok)survivors++;
  }
 }
}
console.log({points,profiles,graphChecks,collisions,survivors});
```
