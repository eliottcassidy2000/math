# The exact binary parity-fold minimum at every delay

2026-12-12. The [five-fold upper construction](https://github.com/eliottcassidy2000/math/commit/8a5b07a40d66bd246720c241e42f9d666a2ffd58) defeats the unrestricted popcount conjecture but leaves the four-versus-five boundary. Here it is classified exactly. In the **binary deletion model** start at Y=1+X in F₂[X], multiply by Y per step, and delete only present monomials. Require first extinction exactly at depth d>=1, and set n=d+1. The minimum number of deletions is

    min(1+popcount(n), 5).

In particular every delay with at least four set bits in d+1 needs five, and none needs more. This does not settle which histories lift to integer comparison chambers. The lower bound below uses a short arithmetic case split and a complete 487-state finite certificate, **not** a scan over a bounded range of n.

## Reductions for at most four folds

Write S(s) for the support of Y^s (the binary submasks of s). The final row before deletion is nonzero and divisible by Y, so it has positive even weight. If there are no earlier deletions, a final budget at most four means popcount(n)<=2. Otherwise the only possible final weight is two. Write its polynomial as X^u+X^v, with u<v, and write q=2^v2(v−u) for its exact Y-adic order. Then
     
    (X^u+X^v)/Y^q = X^u ∑_(j=0)^((v−u)/q−1) X^(qj),

a progression of odd length and dyadic step q.

We use the following elementary observation. If S(s) has at least four sites, and removing one site leaves an arithmetic progression of dyadic step H, then s=H(2^i−1) for some i. Indeed, any set bit of s below H's bit position splits S(s) into two equal groups with distinct residues modulo H; removing one cannot put it into a single class. So H divides s. After scaling by H the remaining support is consecutive. If the submask set of the scaled s is not consecutive to begin with, its lowest zero bit below a higher one splits it into at least two equal blocks of consecutive positions separated by gaps. Its longest consecutive run is at most half its size. This contradicts keeping all but one of at least four sites.

With one earlier deletion at bare Pascal order s (physical time s−1), the final polynomial is Y^(n−s)(Y^s+X^a). Its Y-adic order is n−s, so q=n−s and S(s) minus one site is the stated progression. If S(s) has two sites, n is a sum of two powers of two. Otherwise the observation makes n=s+q a power of two. This also gives the all-delay lower bound for budget three.

With two simultaneous earlier deletions at order s, write their distinct sites a,b and let r=2^v2(b−a). Since a,b are submasks of s, its r-bit is 1. If r=s, the two deletions clear a two-point row too early, so r<s. The exact Y-order of Y^s+X^a+X^b is r, and q=n−s+r>r. Hence after the deletions the remaining support is a progression of pairs of step r, with pair starts spaced by q:
     
    Y^s+X^a+X^b = X^u(1+X^r) ∑_(j=0)^((v−u)/q−1) X^(qj).

If popcount(s)<=3 then n=s−r+q has popcount<=3. Otherwise removing two sites from S(s) cannot put it into one residue class modulo r if a lower bit is present, by the same half-support split. Thus scale exponents by r. The removed sites then have opposite parity, and s/r is odd. Project onto even exponents and divide by two. This removes one site from the Pascal support of (s/r−1)/2, leaving an arithmetic progression of step q/(2r). By the observation, s=q(2^i−1)+r, forcing n=q·2^i, again allowed.

## Distinct early times: a ten-register closed finite check

Let the two earlier deletion atoms be X^a Y^b and X^c Y^q, ordered in time, so b>q>0. Here the exponent of the later atom really is q: factor its Y-power out of the final polynomial, and evaluate the bracket at X=1, leaving only that atom. The required polynomial identity is
     
    Y^n + X^a Y^b + X^c Y^q + X^u + X^v = 0,

with q a single bit, u<v, and the lowest differing bit of u,v exactly q. We require n−b>=2, a<=n−b, c<=n−q, and u,v<=n. The first deletion is live iff a is a submask of n−b. The second is live iff the XOR of the following predicates equals one:

    c ⊆ n−q;
    c>=a and (c−a) ⊆ (b−q).

All these tests use only fixed-width binary borrows and Boolean flags, least significant digit first. A legal history with this terminal identity cannot have extinguished earlier: multiplying zero and making legal deletions cannot produce a nonzero pre-final row.

To check the polynomial identity on the same digit stream, retain two registers per atom, for a possible +1 carry on its X exponent. A relation is a ten-bit XOR of registers. Split each current relation into its even- and odd-degree Cartier sections, using just the low bits of each exponent. If the effective low X digit is alpha and the low Y digit beta, after writing the remaining powers as squares the small factor is X^alpha(1+X)^beta. For alpha=beta=1 its even contribution has X exponent carry +1, and its odd contribution no extra carry. In all other cases the transitions are read directly from 1, X or 1+X. Both sections must vanish. Therefore the row space of section relations can be reduced after each digit, without weakening any test; discarding exact dependent rows does not identify distinct future atoms. A relation supported on just one atom's registers is impossible (it is a nonzero monomial times 1, X or 1+X), so discard such a branch immediately.

At the terminal step all unused exponent digits are zero. A remaining relation evaluates to a polynomial of degree at most one, and is zero iff both carry-parities are even. Combine this test with the arithmetic and liveness flags and a popcount register capped at four. The replay below reaches closure after **487** distinct combined states and **1,492** permitted transitions out of those states (counting labels even when they coalesce). There are terminal accepting states at clipped weights 1, 2 and 3, and **none at weight 4**. This is exhaustive for arbitrary input word length: a longer digit string only revisits a previously explored finite state or one of its already enumerated successors. The reported small witnesses are separately replayed on the physical binary tape as positive controls.

Finally the [binary-stage construction](https://github.com/eliottcassidy2000/math/commit/e7ed4dbe9a0544737092ed017b7c57436828e014) attains 1+popcount(n) when that is at most four, and the overlapping-pulse construction attains five at all other widths. Combined with the lower bound this yields the exact formula.

Archive connections:
- [Artin–Schreier support parity along dyadic exponent rays](https://github.com/eliottcassidy2000/math/commit/a004c8b04e72fa095f560757a905359ed54911ab) suggested first splitting the sparse relation by its low digit, so cancellation at a different dyadic address cannot be counted by accident.
- [The tournament determinant lens](https://github.com/eliottcassidy2000/math/commit/22bb23520c20903cf52340bbbaa71ecf985e175f) motivated retaining a bank of exact linear relations rather than a scalar polynomial complexity score.
- [Depth-three residue point-pair saturation](https://github.com/eliottcassidy2000/math/commit/48abf9f076bf48c68a41a03f54498b392d65be9c) suggested checking closure of the finite transition state space instead of extrapolating from a bounded list of successful histories.

```js
function fourFoldSearch(limit=2500000) {
  const N=1024, whole=1|4|16|64|256, E=[],O=[], inputs=[];
  for(let h=0;h<128;++h){
    const [n,b,q,a,c,u,v]=Array.from({length:7},(_,i)=>(h>>i)&1);
    inputs.push([n,b,q,a,c,u,v]);
    const ea=new Uint16Array(N),oa=new Uint16Array(N),aa=[0,a,c,u,v],bb=[n,b,q,0,0];
    for(let z=0;z<10;++z){
      const i=z>>1, k=aa[i]+(z&1),l=k&1,c0=k>>1;
      ea[1<<z]=!l?1<<(2*i+c0):bb[i]?1<<(2*i+1):0;
      oa[1<<z]=l||bb[i]?1<<(2*i+c0):0;
    }
    for(let x=1;x<N;++x)if(x&(x-1)){const y=x&-x;ea[x]=ea[y]^ea[x^y];oa[x]=oa[y]^oa[x^y];}
    E.push(ea);O.push(oa);
  }
  const bases=[],bids=new Map();
  function pushBasis(A) {
   const v=new Uint16Array(10);
   for(let x of A)while(x){const i=31-Math.clz32(x);if(v[i])x^=v[i];else{v[i]=x;break;}}
   for(let i=0;i<10;++i)if(v[i])for(let j=i+1;j<10;++j)if((v[j]>>i)&1)v[j]^=v[i];
   for(let z=0;z<5;++z)for(let t=1;t<=3;++t){
     let x=t<<(2*z);while(x){const y=v[31-Math.clz32(x)];if(!y)break;x^=y;}if(!x)return -1;
   }
   const B=Array.from(v).filter(Boolean), key=B.join();
   if(bids.has(key))return bids.get(key);const i=bases.length;
   const odd=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
   const finals=B.every(x=>!odd(x&0x155)&&!odd(x&0x2aa));
   bases.push({B,T:new Int32Array(128).fill(-2),finals});bids.set(key,i);return i;
  }
  function go(id,h){const row=bases[id],t=row.T[h];if(t!==-2)return t;const a=[];
   for(const x of row.B){a.push(E[h][x],O[h][x]);}
   return row.T[h]=pushBasis(a);
  }
  const seed=[pushBasis([whole]),0,0,1,0,0,0,0,0,0,0,0,0,0,0,1,1];
  // id, seen(q), mass, first, n-b,n-q,n-b-a,n-q-c,n-u,n-v,b-q,v-u,c-a,
  // high(n-b), bNEq, bare(c..n-q), shifted(c-a..b-q).
  const seen=new Map([[seed.join(),0]]),q=[seed],back=[[-1,0]];let edges=0;const terminals=[0,0,0,0,0],witnesses=Array(5).fill(null);
  function found(i){const a=[];while(i){a.push(back[i][1]);i=back[i][0];}a.reverse();return inputs[0].map((_,j)=>a.reduce((s,h,k)=>s+(BigInt(inputs[h][j])<<BigInt(k)),0n).toString());}
  for(let i=0;i<q.length;++i){
   const [id,seenQ,mass,first,nb,nq,ca,cc,cu,cv,bq,vu,sa,high,ne,bare,shift]=q[i];
   if(seenQ&&high&&ne&&ca>=0&&cc>=0&&cu>=0&&cv>=0&&bq>=0&&vu>=0&&
      (bare^+(shift&&sa>=0))&&bases[id].finals){++terminals[mass];if(!witnesses[mass])witnesses[mass]=found(i);}
   for(let z=0;z<128;++z){
    const [n,b,h,a,c,u,v]=inputs[z];
    if(h&&seenQ||!seenQ&&((u^v)!==h))continue;
    const m1=nb+n-b,m2=nq+n-h,bd=bq+b-h,cd=sa+c-a;
    if(a&&!(m1&1))continue;
    const b0=bare&&(!c||(m2&1)),s0=shift&&(!(cd&1)||(bd&1));
    if(!b0&&!s0)continue;
    const I=go(id,z);if(I<0)continue;
    const A=[I,seenQ|h,Math.min(4,mass+n),0,m1>>1,m2>>1,(ca+n-b-a)>>1,(cc+n-h-c)>>1,
      (cu+n-u)>>1,(cv+n-v)>>1,bd>>1,(vu+v-u)>>1,cd>>1,high|(!first&&(m1&1)),ne|(b^h),+b0,+s0];
    ++edges;const key=A.join();if(seen.has(key))continue;
    seen.set(key,q.length);q.push(A);back.push([i,z]);if(q.length>limit)return {hitLimit:true,examined:i,states:q.length,bases:bases.length,edges};
   }
  }
  return {states:q.length,bases:bases.length,edges,terminals,witnesses};
}
const result=fourFoldSearch();
if(result.states!==487||result.edges!==1492||result.terminals.join()!=="0,3,3,2,0")
  throw Error("closure differs");
for(const w of result.witnesses.filter(Boolean)){
  const [n,b,q,a,c,u,v]=w.map(Number);
  const M=new Map([[n-b-1,[a]],[n-q-1,[c]],[n-1,[u,v]]]);
  let row=3n;
  for(let t=1;t<n;++t){
    row^=row<<1n;
    for(const i of M.get(t)??[]){const z=1n<<BigInt(i);if(!(row&z))throw Error("dead tap");row^=z;}
    if((row===0n)!==(t===n-1))throw Error("wrong extinction");
  }
}
console.log(result);
```
