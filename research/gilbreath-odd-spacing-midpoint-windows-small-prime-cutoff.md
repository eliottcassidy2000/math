# Sharp zero-large-divisor cutoffs for odd-spacing Gilbreath midpoint windows

In the [cap-18 exact packet](https://github.com/eliottcassidy2000/math/blob/69fc54ed04492a03155ebffdc4704b4a9e2099bf/research/gilbreath-exact-00100-cap-eighteen-prime-admissible-lift.md) put L for the number of equal-offset marks in the flat run; L≡3 or 7 mod 8 in the two phases (phase 0 or 4). Marked primes are assumed greater than L. Take A **odd** in the forms x+2jA+C_j. A window is small-prime sponsored if each integer in it has a prime divisor ≤L (and is greater than that divisor). At midpoint radius 2 or 3, the sharp first eligible L for sponsoring *every midpoint window* is:

| phase | radius 2 | radius 3 |
|---|---:|---:|
| 0 | 35 | 43 |
| 4 | 39 | 47 |

This strengthens the [constant-size large-auxiliary-prime cover](https://github.com/eliottcassidy2000/abstract-structures/blob/2d996f7df0986ca601165176e09036763287a05c/abstract-concepts/gilbreath-full-midpoint-radius-two-three-sharp-divisor-price.md) when ordinary primes up to L may sponsor probes: at these cutoffs and beyond, **zero** large auxiliary primes are needed. This does not clear every position in the intervening prime gaps.

## Why the finite test is necessary and sufficient

The L consecutive flat marks x+2jA+70 force p|A for every odd prime p≤L; otherwise one of the L marks is divisible by p and is greater than p. Since x is odd, and x+(2j+1)A+c has even parity precisely when c is even, prime 2 sponsors every even offset. For each odd p≤L the marked offsets C prohibit the residue r=−x mod p from the set C mod p. Any chosen allowed r sponsors **all** remaining odd offsets c≡r mod p, but a single p cannot sponsor two different residues. After collapsing repeats in the flat run, the odd offsets in each radius window and the set of marks are independent of L. This is exactly a covering problem with at most one residue per prime, not one large-prime line per window.

The replay selects the least-supported uncovered offset and tries every compatible sponsorship. For each phase a failure at the preceding admissible length proves failure at all earlier lengths by monotonicity. A success gives a bank of independently compatible residue constraints on x, with A=0 at each chosen odd prime. For other odd primes the original marked offsets miss a residue, so the marked forms remain locally admissible; combine the finite chosen congruences and A odd, x odd by CRT. The [finite-complexity prime-forms construction](https://github.com/eliottcassidy2000/abstract-structures/blob/8eee01553d0e961b4de7f833ba5da221520dd834/abstract-concepts/gilbreath-true-midpoint-probes-sharp-two-unit-repair.md) makes the marks prime and the sponsored integers larger than their divisors. Larger eligible L can retain the same sponsors. In particular the argument does not use a prime-tuple conjecture or claim that the prime packet is consecutive.

```js
const primes=Array.from({length:48},(_,i)=>i).filter(p=>p>=3&&
  Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(q=>p%q));
const mod=(x,p)=>(x%p+p)%p,bit=i=>1n<<BigInt(i);
for(const [phase,R,first] of [[0,2,35],[0,3,43],[4,2,39],[4,3,47]]){
 const C=(phase?[0,4,4,18,34,34]:[0,0,4,18,34,34])
  .concat([70,70,70],phase?[102,130,150,174,174]:[102,130,150,174,190]);
 const Q=[...new Set(C.slice(1).flatMap((c,i)=>
   Array.from({length:2*R+1},(_,j)=>(c+C[i])/2+j-R).filter(c=>c%2)))].sort((a,b)=>a-b);
 function feasible(L){
  const all=primes.filter(p=>p<=L).flatMap((p,j)=>{
   const F=new Set(C.map(c=>mod(c,p))),M=new Map();
   Q.forEach((c,i)=>{const r=mod(c,p);if(!F.has(r))M.set(r,(M.get(r)||0n)|bit(i));});
   return [...M].map(([r,mask])=>({p,j,r,mask}));
  });
  const QMenu=Q.map((_,i)=>all.filter(o=>o.mask&bit(i))),bad=new Set();
  function go(S,U){
   if(!S)return [];
   const id=[S,U].join('/');
   if(bad.has(id))return null;
   let opt=null;
   for(let i=0;i<Q.length;i++)if(S&bit(i)){
    const list=QMenu[i].filter(o=>!(U&bit(o.j)));
    if(opt===null||list.length<opt.length)opt=list;
    if(!opt.length)break;
   }
   for(const o of opt){const a=go(S&~o.mask,U|bit(o.j));if(a)return [[o.p,o.r],...a];}
   bad.add(id);return null;
  }
  return go(bit(Q.length)-1n,0n);
 }
 if(feasible(first-8)!==null)throw Error('earlier phase');
 const W=feasible(first);
 if(!W||new Set(W.map(w=>w[0])).size!==W.length||
    C.some(c=>W.some(([p,r])=>mod(c,p)===r))||
    Q.some(c=>!W.some(([p,r])=>mod(c,p)===r)))throw Error('sponsor bank');
}
```
