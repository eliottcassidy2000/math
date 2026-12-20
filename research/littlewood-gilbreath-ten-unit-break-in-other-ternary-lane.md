# The other ternary lane first breaks at the ten-unit cap

For prime q≥23 with q≡2 mod 3, let H bound the half-gaps of consecutive odd primes supporting a positive run of q-multiples in the second normalized absolute-difference row. When H=q+t, the sharp uniform admissible lengths for t=6,7,8,9 are **4,8,8,10**. They are unconditional upper bounds for actual primes. At t=10 there is no uniform bound across q for admissible shapes, and none for actual primes conditional on Dickson. Together with the [first thresholds](https://github.com/eliottcassidy2000/math/blob/7b557b79bfe3dabe26bc810631676514ad098172/research/littlewood-gilbreath-odd-prime-four-unit-ceilings-five-unit-break.md), this is the first break in the q≡2 lane; the q≡1 lane already breaks at t=5.

## Exact finite ceiling

Inside the cone, all output values equal q because H−1<2q. The first differences alternate r and q+r for 0≤r<t. Since q>2t, every positive-output word has a long edge and all its raw labels lie in the two named shores [1,t] and [q+1,q+t]. A long edge joins a to q+r+a with 1≤a≤t−r; an adjacent short edge (even at a terminal end) cannot leave the corresponding shore. Search on the alternating labeled graph, rejecting a prefix when its sums cover a full wheel. Starting at offset zero is harmless, since coverage is translation invariant. A genuine start ≤13 is not exceptional: the initial second difference for those primes is less than 23, by the initial primes through 23. All wheel primes in this finite check are therefore smaller than the first prime of a qualifying run.

The exact admissible answers by q mod 5, listed in the order 1,2,3,4, are:
- t=6: 4,4,4,4.
- t=7: 5,8,6,8; columns 2 and 4 fall to 6 at q≡5 mod 7.
- t=8: 6,8,6,8; the same two corrections.
- t=9: 7,8,8,10; column 2 falls to 6 at q≡5 mod 7, and column 4 falls to 9 at q≡1 mod 7 or 8 at q≡5 mod 7.

The executable check tests every compatible class mod 3·5·7·11·13. In each class the full wheel leaves the same maximum as mod 3,5,7. The winners have at most thirteen marks, so any prime larger than 13 is inactive. In particular q=23 attains the shape ceiling at t=6, q=29 at t=7 and 8, and q=59 at t=9. Uniform maxima thus need no unproved claim about existence of primes in the parameter classes. Transferring actual marked positions and guarding every skipped position still uses the prime-tuples conjecture.

## Why seeing a cycle is not enough

At t=7 the mod-3 automaton already permits the four-gap word (3,q+5,q+7,5) and its reversal. Its advance is 2(q+10), which is never zero mod 5 for the primes in question. Repeating it forces a forbidden mark mod 5. The new loop at t=10 instead uses **(6,q+8,q+10,8)**, alternating q+2,2, with advance 2(q+16). For an N-gap prefix choose prime q≡−16 modulo every odd prime up to N+1. This is a reduced CRT class (16 has no odd prime divisors), and [Dirichlet's theorem](https://dms.umontreal.ca/~koukoulo/documents/publications/pnt.pdf) supplies arbitrarily large q. The interval's prefix offsets lie in {0,6,−2,−8} at each such prime. This set misses a class at 3 and has at most four sites at every other odd prime. The prime 2 sees only even full offsets, and larger primes cannot be covered by N+1 marks. The resulting N−2 positive outputs are therefore admissible for arbitrary N. This is the same four-mark mechanism as the [five-unit rotating cut](https://github.com/eliottcassidy2000/math/blob/1c8c53cb29b9ca0c65efa35700b39ee0e2352e4c/research/littlewood-gilbreath-five-unit-first-blocker-rotating-cuts.md), but the fixed mod-5 barrier delays it in this lane.

```js
function longest(q,t,P=[3,5]){
 const A=[...Array.from({length:t},(_,k)=>k+1),...Array.from({length:t},(_,k)=>q+k+1)],F=P.map(p=>(1<<p)-1);let max=0,Ws=new Set();
 function d(r,l,w,a,m) {
  if(w.length>max){max=w.length;Ws=new Set();}
  if(w.length===max)Ws.add(w.map(x=>x>t?"q+"+(x-q):x).join(","));
  if(w.length>36)throw Error("cycle");
  for(const v of A) if(Math.abs(v-w.at(-1))===r+l*q){
    const b=a+v,j=m.map((x,i)=>x|(1<<(b%P[i])));
    if(j.some((x,i)=>x===F[i]))continue;
    d(r,1-l,[...w,v],b,j);
  }
 }
 for(let r=0;r<t;r++)for(let l=0;l<2;l++)for(const v of A)d(r,l,[v],v,P.map(p=>1|(1<<(v%p))));
 return [max-2,[...Ws]];
}

const maxes=[0,0,0,0],P=[3,5,7,11,13],M=15015;
let n=0;
for(let q=M;q<2*M;q++)if(q%3===2&&P.every(p=>q%p))
 for(let t=6;t<=9;t++){
  const a=longest(q,t,[3,5,7])[0],b=longest(q,t,P)[0];
  if(a!==b)throw Error([q,t,a,b]);
  const s=q%5,r=q%7;
  let want=t===6?4:t===7?[0,5,8,6,8][s]:t===8?[0,6,8,6,8][s]:[0,7,8,8,10][s];
  if((t===7||t===8)&&(s===2||s===4)&&r===5)want=6;
  if(t===9&&s===2&&r===5)want=6;
  if(t===9&&s===4&&(r===1||r===5))want=r===1?9:8;
  if(a!==want)throw Error([t,q,a,want]);
  maxes[t-6]=Math.max(maxes[t-6],a);n++;
 }
if(n!==11520||maxes.join()!=="4,8,8,10")throw Error("ceiling");
```

## At the ten-unit break the first-blocker clock is literally the five-unit clock

The mod-3 graph at t=10 has precisely the old loop, the new loop, and their reversals; no directed path connects distinct cycles and there are at most six off-cycle inputs. The exact replay is below. On the old loop mod 5 the maximum hit spacing is 11 (evaluate the four unit inverses); on the new loop use p, the first odd prime not dividing q+16, and j=(2(q+16))⁻¹ mod p. Its chronological hit indices are

    0,  −24j+1,  8j−2p,  32j−1      (mod 4p).

Indeed the half-offsets are 0,6,S/2−2,S−8 with S=2(q+16). Substituting j′=2j **exactly** reproduces the five-unit indices at every p, not just their limiting circle. The forbidden q≡0 phase becomes 16j′=1, also the same. Here p≠q: if it were, the product of the odd primes less than q would divide q+16, impossible already at q=23 and preserved at each next prime by Bertrand's postulate. Thus the [exact same rounded maximum M(p), including the exceptional p=41](https://github.com/eliottcassidy2000/math/blob/3e02b9d37a16f5a730542013c2e707a9c7c22962/research/nemenyi-gilbreath-five-unit-exact-blocker-rounding.md), applies. Later blockers and the collars are not preserved by that substitution.

In particular at fixed q every actual ten-unit run has at most **M(p)+5** positive outputs. A pure cycle can have at most G−2 raw gaps between successive hits, add six off-cycle gaps, then subtract two to count outputs; at most three initial raw gaps need be discarded to get above p, because p≤q and one of the first three inputs is a high gap. If the word uses the old loop, its cutoff 11 in place of M(p) is smaller; an acyclic word has at most six raw inputs. This also gives O(log q) at fixed q, with sharp (20/7)p+O(1) leading scale for admissible words along suitable CRT classes by the same construction as before.

```js
function board(q,r,t=6){
const A=Array.from({length:2*t},(_,i)=>i<t?i+1:q+i-t+1);
const V=A.flatMap(a=>[1,2].flatMap(z=>[0,1].filter(l=>(z-a)%3!==0).map(l=>[a,z,l])));
const E=V.map(([a,z,l])=>V.flatMap(([b,y,h],i)=>(Math.abs(a-b)===r+q*l&&(z+b)%3===y&&h===1-l)?[i]:[]));
return [V,E];}
function audit(q,r,t){
const [V,E]=board(q,r,t), cycles=[];
for(let u=0;u<V.length;u++){
 function go(path){ for(const v of E[path.at(-1)])if(v===u)cycles.push(path);else if(v>u&&!path.includes(v))go([...path,v]); }
 go([u]);
}
const c=V.map((_,i)=>cycles.findIndex(W=>W.includes(i)));
let spare=0;
function tr(u,W,old,n){
 if(W.includes(u))return;
 let k=c[u]; if(k>=0&&old>=0&&k!==old)throw Error("cycles communicate");
 let m=n+(k<0?1:0);spare=Math.max(spare,m);
 for(const v of E[u])tr(v,[...W,u],k<0?old:k,m);
}
for(let i=0;i<V.length;i++)tr(i,[],-1,0);
return [cycles.map(W=>W.map(i=>V[i][0])),spare];
}
for(let r=0;r<10;r++){
 const [W,n]=audit(29,r,10);
 if(n>6)throw Error("collar");
 if(r===2 ? W.map(w=>w.join()).join("/")!=="3,34,36,5/3,5,36,34/6,37,39,8/6,8,39,37" : W.length)
 throw Error("cycles");
}
```
